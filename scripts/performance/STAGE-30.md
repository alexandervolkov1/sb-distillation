# Stage 30. Solver and grid performance

The comparison starts at `09ad4f90f779875b8bde16af953eed14a61d3445` with the Stage 29 experimental conditions and numerical tolerances. The benchmark covers five single-problem locations, the 189-point operating mesh per model, and the complete map grid. [Stage 29 study](../cpim-verification/STAGE-29.md)

## Measurement protocol

The host runs Windows 10 Pro 22H2 on an AMD Ryzen 5 6600H with 6 physical cores and 12 logical processors. It was plugged into AC power with the Balanced power plan. The JVM was Temurin 25.0.4.1+1-LTS with Clojure 1.12.6 and a 512 MiB fixed heap. The Clojure launcher also supplies `-XX:-OmitStackTraceInFastThrow`. Timing and JFR runs use separate JVMs.

Single-case and reference-grid measurements follow five untimed passes over both models. Each measured single-case batch contains 12 solves at the same operating point. Each reference batch solves all 189 prepared problems for one model. Preparation is outside the timers. The dense-grid benchmark follows three untimed reference passes and includes problem preparation and scalar aggregation. HTML timing includes JVM startup, notebook evaluation and file generation. Each HTML run starts a new JVM. The HTML script moves the active cache file between cold runs and preserves any pre-existing active cache.

The Clojure harness reads total JVM thread allocation from HotSpot's ThreadMXBean and collection counts and time from the garbage collector MXBeans. Allocated bytes are cumulative traffic during a batch. JFR allocation samples estimate the distribution of that traffic. Tests and independent SciPy verification run separately from timed batches.

The original run saved two round-trip EDN references under `target/stage30/`. The comparison checks the serialized representation, including double values and result ordering.

| Reference | Contents | SHA-256 |
|---|---|---|
| `reference-grid.edn` | 20,008 ordered map rows | `8142ea8fd840d52a7dc76e8a9ec3a4bdf28a0bec1cbf80aaa45be78247af1bb5` |
| `reference-profiles.edn` | 378 complete solves with accepted-node profiles and diagnostics | `221f3842395c069ec324eda48e1afe859248b573179c0637b5160c59ee74ec60` |

## Initial JFR profile

The original run recorded 4,716 execution samples over nine passes of the reference grid for both models. Clojure hashing and persistent-map association accounted for 8.29% and 6.28% of the top frames respectively. Sequence creation and access appeared repeatedly at the top of the profile. `Double.valueOf` accounted for 4.24% of execution samples and 10.72% of sampled allocation weight. `PersistentVector.chunkedSeq` and the single-collection `map` call site accounted for 13.86% and 13.73% of allocation weight. The profile includes JVM startup and compilation, so these percentages identify probable hotspots without attributing wall time to a particular source line.

The RK4 stage assembly and error estimator traverse short vectors through lazy multi-collection maps. Shared local transport allocates a coefficient map per RHS evaluation, and CPIM adds two effective diffusivities to that map. The starting profile therefore supports measuring indexed RK4 traversal first, then reducing RHS map construction and testing primitive operations.

The indexed revision's JFR profile shifted the largest remaining sampled costs toward hashing and array-map association (16.57% and 13.79% of execution samples). Double boxing accounted for 25.70% of sampled allocation weight, and the two transient-vector buffer allocation sites accounted for a further 22.66%. The initial compiler scan emitted 254 boxed-math warnings and zero reflection warnings when loading the calculation namespaces. The warning count includes generic and boundary functions with different call frequencies.

## Measured changes

| Revision | 189 CPIM cases, median s | 189 DGM cases, median s | CPIM / DGM allocated GB per batch |
|---|---:|---:|---:|
| Stage 29 baseline | 3.189 | 2.584 | 5.551 / 4.735 |
| Indexed RK4 vector traversal | 1.407 | 0.924 | 2.207 / 1.656 |
| Fixed-field local transport values in both model RHS functions | 0.853 | 0.853 | 1.554 / 1.464 |
| Direct construction of binary vectors and primitive RK4 arithmetic | 0.619 | 0.630 | 0.777 / 0.750 |

The indexed traversal keeps one dimension-independent RK4 with the original stage sequence and validity checks. The fixed-field transport state avoids per-RHS map allocation and gives CPIM both effective diffusivities without adding entries to a map. The existing diagnostic map functions and coefficient formulas remain available. Direct construction of vectors of length two uses the same component function as the general vector path. The widened arithmetic for exceptional slopes and step sizes remains available. Each accepted kernel change passed the automated suite and reproduced all 378 complete reference solutions.

### Shooting profile experiment

A temporary integration option skipped inserting accepted points into the profile vector. The experiment compared complete trial profiles, endpoint-only trials, and endpoint-only trials followed by reintegration of the selected flux. Each mode used six timed 189-case batches per model after warmup, with the mode order rotated between passes. Final states and diagnostics matched. The reintegration also reproduced the complete profile.

| Prototype mode | CPIM median s | DGM median s | CPIM / DGM allocated GB |
|---|---:|---:|---:|
| Complete profiles in all trials | 0.6034 | 0.6271 | 0.811 / 0.750 |
| Endpoint only | 0.6054 | 0.6160 | 0.791 / 0.734 |
| Endpoint and final reintegration | 0.6323 | 0.6493 | 0.839 / 0.776 |

Endpoint-only integration reduced allocation by 2.4% for CPIM and 2.2% for DGM. Its latency change ranged from a 0.3% increase to a 1.8% decrease across the model medians. Rebuilding the chosen profile added 4.8% and 3.5% to the model runtimes. The production solver retains its current trial profiles and failure handling.

Dedicated two-variable RK4, mutable pressure arrays and alternate integration or root-finding algorithms were left out. Vector construction delivers the measured small-state improvement within the generic solver. New numerical algorithms would require a separate validation study.

## Worker scaling

The original sequential grid took a median of 239.57 s (238.48–240.66 s) over the two clean passes. The first pass, 240.40 s, was excluded because a JFR export overlapped its early portion. The optimized worker measurements used three passes per width, with other jobs held until the benchmark completed. Every pass at every worker count reproduced the original ordered scalar grid byte for byte.

| Workers | Median s | Min–max s | Speedup over optimized serial | Allocated GB, median | Collections, median | GC time, median ms |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 51.76 | 51.56–51.90 | 1.00× | 60.75 | 189 | 218 |
| 2 | 25.15 | 25.06–25.49 | 2.06× | 60.70 | 189 | 193 |
| 4 | 13.43 | 13.42–13.78 | 3.85× | 60.71 | 190 | 176 |
| 6 | 11.47 | 11.21–11.77 | 4.51× | 60.70 | 190 | 202 |
| 12 | 9.01 | 8.96–9.28 | 5.74× | 60.71 | 191 | 246 |

Twelve workers gave the lowest median on this host. The table uses the repeated twelve-worker measurements after adding a type hint to resolve the executor's `submit` overload at compile time. The earlier series measured 9.06 s. The default uses the available processors reported by the JVM up to twelve. Set `:workers 1` for serial runs or use a smaller worker count to reserve capacity for other work. Each invocation owns its executor and emits the same setpoint, temperature, diameter and model order. The pure-vapor solve is shared between its two panels. The cache key omits the worker count.

## Final benchmark

Times are medians with the observed minimum and maximum in parentheses. Single-problem times refer to the central case at 700 °C, 10 mm and 20% RRG. The original implementation runs the full grid sequentially.

| Metric | Baseline | Optimized | Speedup |
|---|---:|---:|---:|
| Single CPIM solve, ms | 17.26 (16.97–17.63) | 3.37 (3.33–3.51) | 5.12× |
| Single DGM solve, ms | 14.52 (14.45–14.71) | 3.61 (3.50–3.65) | 4.03× |
| 189 CPIM solves, s | 3.189 (3.176–3.214) | 0.632 (0.630–0.637) | 5.04× |
| 189 DGM solves, s | 2.584 (2.576–2.601) | 0.640 (0.637–0.644) | 4.04× |
| Full grid, one worker, s | 239.57 (238.48–240.66) | 51.76 (51.56–51.90) | 4.63× |
| Full grid, fastest worker count, s | 239.57 (238.48–240.66) | 9.01 (8.96–9.28) | 26.59× |
| HTML without grid cache, s | 275.03 (270.60–279.47) | 24.34 (24.32–24.36) | 11.30× |
| HTML with grid cache, s | 8.51 (8.47–8.55) | 8.42 (8.41–8.44) | 1.01× |

Two independent JVM launches were timed per HTML mode and revision. Within the cold HTML command, the scalar calculation took a median of 266.07 s on the original revision and 16.36 s on the optimized revision. The application starts with a cold JIT in these runs, which explains part of the gap to the separately warmed grid benchmark. Cached render time is largely insensitive to the numerical optimizations.

| Control location, °C / mm / % | Model | Original ms | Optimized ms | Speedup |
|---|---|---:|---:|---:|
| 680 / 6 / 30 | CPIM | 17.72 (17.56–18.44) | 3.70 (3.64–3.72) | 4.78× |
| 720 / 12 / 10 | CPIM | 18.46 (18.31–19.04) | 3.62 (3.59–3.64) | 5.10× |
| 680 / 12 / 10 | CPIM | 15.40 (15.26–15.90) | 3.04 (3.02–3.14) | 5.07× |
| 720 / 6 / 30 | CPIM | 18.91 (18.59–19.18) | 3.83 (3.80–3.90) | 4.94× |
| 680 / 6 / 30 | DGM | 18.42 (18.27–18.74) | 4.91 (4.85–5.10) | 3.75× |
| 720 / 12 / 10 | DGM | 14.88 (14.72–15.17) | 3.66 (3.64–3.74) | 4.07× |
| 680 / 12 / 10 | DGM | 10.71 (10.61–10.93) | 2.62 (2.54–2.66) | 4.09× |
| 720 / 6 / 30 | DGM | 19.65 (19.22–19.76) | 5.10 (5.07–5.15) | 3.86× |

Central-case allocation fell from 29.91 MB to 4.18 MB per CPIM solve and from 27.12 MB to 4.27 MB per DGM solve. On the full serial grid it fell from 407.50 GB to 60.75 GB. The collector counters fell from about 1,272 collections and 1,302 ms to 189 collections and 218 ms per serial grid. The savings primarily reduce allocation and traversal work. Collector time represents a small fraction of wall time.

The final compiler scan reported 231 boxed-math warnings and zero reflection warnings. Double boxing remained the largest JFR allocation site at 62.33% of the smaller sampled total. Hash lookups for constant-coefficient maps and vector access also remain visible in the final CPU profile. The generic numeric APIs and vector profiles still account for some allocation.

## Numerical and rendering verification

`clojure -M:test` passed 105 tests and 2,038 assertions. Regenerating the CPIM and DGM ideal-sink references reproduced the two historical fixtures. The 378 saved Stage 29 solutions matched the optimized results byte for byte, including the accepted numerical profiles and solver diagnostics.

| Independent Stage 29 check | CPIM | DGM |
|---|---:|---:|
| Cases compared with SciPy DOP853 and Brent | 189/189 | 189/189 |
| Maximum relative mass-flow difference from SciPy | 2.616e-5 | 2.741e-5 |
| Maximum station pressure difference from SciPy, Sb₄ / H₂, Pa | 9.972e-4 / 1.195e-4 | 9.919e-4 / 1.514e-4 |
| Admissible and converged dense problems | 7,503/7,503 | 7,503/7,503 |
| Largest dense-grid absolute inlet residual, Pa | 9.99970e-4 | 9.99911e-4 |

Both dense CSV files matched the Stage 29 files byte for byte. The dense verifier checked both outlet partial pressures, the inlet coordinate and residual, accepted profile ordering, admissible pressures and compositions, and positive mass flow. Every tested worker count also reproduced the complete scalar grid, including all 2,501 analytical points shared by the pure-vapor panels.

The eight-map HTML was generated with a new cache key. The key on the pinned original revision starts with `f62832d1`, and the optimized key starts with `26378cd7`. The cached scalar rows from both renders match the saved reference byte for byte. The test suite verifies that changing worker count alone keeps the key, and the HTML benchmark verifies that cache hits leave the cache timestamp intact. The browser check covered 20,008 cells, tooltips, contour levels and labels, shared color domain, and both layout widths. The overview, mobile pair and tooltip screenshots each matched the corresponding Stage 29 PNG byte for byte. [Stage 29 verification protocol](../cpim-verification/STAGE-29.md#reproduction)

## Reproduction

Run from the root of the revision under test. To run the same harness against the original revision, create a detached worktree at the baseline SHA and invoke the scripts by absolute path from that working directory. Use separate JFR paths and fresh HTML timing directories for each revision. Keep the shared reference EDN files outside the baseline worktree so both revisions can read them.

```powershell
New-Item -ItemType Directory -Force target/stage30 | Out-Null
$out = (Resolve-Path target/stage30).Path
$runner = (Resolve-Path scripts/performance/benchmark.clj).Path
$heap = @('-J-Xms512m', '-J-Xmx512m')
clojure @heap -M $runner micro 5 5
clojure @heap -M $runner profiles 0 0 "$out/reference-profiles.edn"
clojure @heap -M $runner dense 3 3 1 "$out/reference-grid.edn"
clojure @heap "-J-XX:StartFlightRecording=filename=$out/solver.jfr,settings=profile,dumponexit=true" -M $runner profile 3 6
jfr view hot-methods "$out/solver.jfr"
jfr view allocation-by-site "$out/solver.jfr"
clojure @heap -M -e "(binding [*warn-on-reflection* true *unchecked-math* :warn-on-boxed] (require 'sb-distillation.experiments.time-grid :reload-all))"
./scripts/performance/benchmark-html.ps1 -Output "$out/html" -Passes 2
```

In the original worktree, the two EDN commands create the reference files. Subsequent runs compare the complete scalar vector and the results and profiles of all 378 control solves with these references. Run the dense command with different worker counts in place of its `1` argument to measure scaling.

## Candidates for a later cleanup

- `src/sb_distillation/reference/plot.clj` and its `theme`, `grid-layer` and `contour-points` helpers have no current callers in this repository. Check external notebook usage before retiring them.
- Review the older transport paths in `src/sb_distillation/reference/legacy.clj`, including `empirical-sb-transfer-rate`, `sb4-tube-mass-flow`, `pure-dgm-mass-flow`, `mixed-dgm-mass-flow`, `source-partial-pressures` and its older `rk4-step`. They still support historical regression calculations, so decide how to preserve those reproductions first.
- The CPIM compatibility namespaces `cpim/transport.clj`, `cpim/thermodynamics.clj` and `cpim/solver.clj` and the shared-coefficient aliases in `cpim/model.clj` are possible deprecation candidates. Migrate the tests and studies that call them and check external usage first.
- `scripts/cpim-verification/benchmark.clj` serves the historical Stage 27 comparison. Review whether to archive that entry point with its pinned reproduction instructions after the newer benchmark is established.
