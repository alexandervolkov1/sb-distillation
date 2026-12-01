# sb-distillation

Numerical model of antimony vapor transport through a heated vacuum distillation tube. CPIM and DGM solve the binary Sb₄–H₂ problem, and both share the exact pure Sb₄ solution. [Typst theory report](https://github.com/alexandervolkov1/sb-distillation-theory)

The Stage 29 experiment uses RRG-12 setpoints of 0, 10, 20 and 30%, with a 510 °C receiver imposing 0.349856 Pa of Sb₄ at the outlet. At 0% the maps assume pure Sb₄. The solver also accepts a molar H₂ feed and an explicit Sb₄ outlet pressure for other studies. [Architecture](ARCHITECTURE.md) · [Stage 29 verification and comparison](scripts/cpim-verification/STAGE-29.md) · [Roadmap](ROADMAP.md)

## Project layout

- `src/sb_distillation/` contains the solver, physics, experiment and visualization code.
- `notebooks/sb_distillation/analysis.clj` generates the eight interactive time maps.
- `test/` contains the automated tests and ideal-sink reference fixtures.

## Tests and notebook

Run from the repository root.

```powershell
clojure -M:test
clojure -M:clay -r notebooks/sb_distillation/analysis.clj
```

Clay writes `target/clay/sb_distillation.analysis.html` and caches the calculated map data in `target/distillation-maps/`. [Map verification](scripts/time-maps/README.md)

Set `:workers` in the study map to configure grid concurrency. A value of `1` runs sequentially. Each solve is independent and worker count does not affect the cache key. [Stage 30 benchmark and performance report](scripts/performance/STAGE-30.md)

## Research reproduction

The active Python reference and Clojure study reproduce the ideal-sink and equilibrium-receiver checks. The `stage-30` tag preserves the earlier code, its regression suite and the performance reference point. The Stage 27 benchmark also pins both source revisions. [Stage 29 verification](scripts/cpim-verification/STAGE-29.md#reproduction) · [Historical revisions](docs/STAGE-31.md#historical-reproduction)
