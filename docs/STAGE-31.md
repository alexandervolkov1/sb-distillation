# Stage 31. Project cleanup

The cleanup starts at `e5badd78a82cdd09d65df369161009717c487766` on `refactor/project-cleanup`. The annotated `stage-30` tag points to that baseline. The consumer audit covers tracked code, tests, notebooks, scripts, documentation, and the calculation-source list used by the cache. External projects and notebooks cannot be inventoried from this repository.

## Consumer audit and removals

| Retired code | Consumers in the repository | Disposition |
|---|---|---|
| `reference/plot.clj` | Historical documentation. No executable consumer uses `theme`, `grid-layer`, or `contour-points`. | Removed the module and its private label formatter. The active contour and plotting implementation is in `visualization/time_maps.clj`. |
| `reference/legacy.clj` | The old regression suite covered ampoule geometry, vapor pressure, the empirical rate, and historical Knudsen and DGM rates. The thermodynamics suite also compared historical and canonical pressure values. | Removed the historical geometry, vapor-pressure conversions, conductance and Knudsen helpers, transport coefficients, DGM implementation and its RK4 and shooting helpers. Retired four tests specific to that implementation. The canonical thermodynamics suite keeps the old Torr checks and the nine Pa comparison values sampled from the tagged code, with their original tolerances. |
| `cpim/transport.clj` | The active numerical study, CPIM and transport tests, and the historical benchmark. | Removed the aliases for shared defaults, diffusivities and viscosities. Active callers now use `physics.transport`. |
| `cpim/thermodynamics.clj` | The thermodynamics tests. | Removed both saturation-pressure aliases. The tests now call `physics.thermodynamics`. |
| `cpim/solver.clj` | CPIM and shared-solver tests and the historical benchmark. | Removed the solver and trial wrappers and the shared geometry, flow, pressure and option aliases. Active tests call the canonical solver and pass the CPIM derivative function for explicit trials. Wrapper-only assertions retired with the wrapper. |
| Four aliases in `cpim/model.clj` | CPIM model and solver tests. | Removed `prepare-coefficients`, `molecular-resistance`, `inverse-continuum-resistance` and `pressure-resistance` aliases. The tests use the original functions in `physics.common`. |
| `scripts/cpim-verification/benchmark.clj` | The Stage 27 performance study. | Removed the historical entry point from the active tree. Its report points to the pinned worktrees. The Stage 30 benchmark remains active. |

The notebook and visualization did not use any of the retired APIs. The removed files were absent from the cache's calculation-source list. The edited CPIM model remains on that list, so its source change invalidates the old cache entry.

The CPIM and shared `local-coefficients` functions remain as diagnostic interfaces and have mathematical test consumers. The shared solver retains direct trial and bracket inspection, trap and feed preparation, and model selection. These support the active independent verification and alternate operating problems. Ampoule geometry remains available in the tagged code for a future receiver study.

## Historical reproduction

Use detached worktrees to run the historical implementations and regression suites.

```powershell
git worktree add --detach target/stage30-replay stage-30
Push-Location target/stage30-replay
try {
  clojure -M:test
} finally {
  Pop-Location
}
```

| Study | Reproduction revision and instructions |
|---|---|
| Legacy geometry, empirical transport, and compatibility APIs | `stage-30` at `e5badd78a82cdd09d65df369161009717c487766`. The tagged suite passed 105 tests and 2,038 assertions during replay. |
| Original CPIM ideal-sink study | `818e0918928ce83c4514fef654690e51d3a17176`. [Reference and reproduction](../scripts/cpim-verification/README.md#reference-and-reproduction) |
| DGM verification and Stage 27 solver benchmark | `6d72949aa5da4b5a3ed7641ee0b46d1cb006790d` holds the study and harness and shares the measured `src/` and `deps.edn` with `b820561`. Pre-refactor mode uses `818e0918928ce83c4514fef654690e51d3a17176`. A 189-case smoke run passed in each of the three modes. [Verification](../scripts/cpim-verification/DGM.md#reference-and-reproduction) · [Benchmark](../scripts/cpim-verification/DGM.md#performance) · [Dense-grid comparison](../scripts/cpim-verification/COMPARISON.md) |
| Stage 29 equilibrium-receiver study | `09ad4f90f779875b8bde16af953eed14a61d3445`. The Python reference and Clojure study also run on the active tree. [Reproduction](../scripts/cpim-verification/STAGE-29.md#reproduction) |
| Stage 30 performance study | `09ad4f90f779875b8bde16af953eed14a61d3445` is the original implementation and `stage-30` is the optimized comparison. [Reproduction](../scripts/performance/STAGE-30.md#reproduction) |

## Verification

- The active `clojure -M:test` suite passed 101 tests and 2,019 assertions. The independent Python solver regenerated both committed ideal-sink fixtures with identical content after line-ending normalization.
- Independent SciPy DOP853/Brent comparison passed 189 cases per model. The maximum relative mass-flow differences were `2.616e-5` for CPIM and `2.741e-5` for DGM. All 15,006 dense binary problems converged with admissible profiles and inlet residuals below `1e-3 Pa`. Both dense CSV files matched Stage 30 byte for byte.
- All 378 complete solutions matched the Stage 30 EDN reference, including accepted-node profiles and solver diagnostics. All 20,008 ordered map rows matched byte for byte with one and twelve workers. This includes the 2,501 analytical calculations shared across the two pure-vapor panels.
- Clay rendered all eight maps with fresh and cached data. The old cache key starts with `26378cd7` and the cleanup key starts with `e070f113`. Cache hits preserved the file timestamp, and the worker-count test retained the same key across worker counts. The overview, mobile pair and tooltip screenshots matched Stage 30 byte for byte.
- No active source, test, notebook, script or cache-source list references the retired namespaces. The audit resolved 59 local links and 14 GitHub links against the checked-out Git repositories, and opened the manufacturer PDF. The remaining unresolved local link is the example in `AGENTS.md`, pending approval. `git diff --check` passed.

## Size

Line counts include blank lines and comments. The code counts include tracked Clojure, Python and PowerShell files. Markdown sizes use LF-normalized UTF-8 bytes and the `o200k_base` tokenizer.

| Code | Lines at stage-30 | Lines after cleanup |
|---|---:|---:|
| Production `src/` | 2,512 | 1,956 |
| Tests | 2,228 | 2,135 |
| Scripts | 1,208 | 1,164 |
| Notebooks | 71 | 71 |
| Total | 6,019 | 5,326 |

| Context file | Bytes before → after | Tokens before → after |
|---|---:|---:|
| `ARCHITECTURE.md` | 24,025 → 9,448 | 5,756 → 2,305 |
| `ROADMAP.md` | 5,181 → 3,426 | 1,141 → 640 |
| `README.md` | 1,803 → 1,969 | 466 → 485 |
| `AGENTS.md` | 2,864 → 2,864 | 591 → 591 |
| Total | 33,873 → 17,707 | 7,954 → 4,021 |

## Proposed AGENTS.md link update

With separate approval, change the example's link target to `src/sb_distillation/physics/transport.clj`. Its label and code sample can stay as written. [Canonical implementation](../src/sb_distillation/physics/transport.clj)
