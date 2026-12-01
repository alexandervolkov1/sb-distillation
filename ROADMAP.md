# Development roadmap

## Current state

- The CPIM mathematical core is complete and tested. It assembles constant and local coefficients and evaluates both partial-pressure ODE right-hand sides. The seven core functions and seven basic transport functions agree with the pinned report. [Implemented functions](ARCHITECTURE.md#software-architecture)
- The generic numerical core is complete and tested. It provides adaptive RK4 with step doubling and normalized local error control, plus bracketed bisection with exact residual comparisons across numeric types. Tests cover analytical solutions, RK4 convergence, failure diagnostics, and floating-point boundary cases. [Numerical core](ARCHITECTURE.md#numerical-core)
- The original CPIM verification used the ideal sink and the provisional 100–300 ml/h feed scale. All 189 reference-grid cases passed the boundary and pressure checks. The full CPIM boundary-value solution approaches both transport limits in synthetic cases. [Verification study](scripts/cpim-verification/README.md)
- The physical solver validates required inputs before calculation and checks derived values for positivity and finite double representation. Regressions cover conversion and calculation overflow and underflow, mixed numeric types, and zero flow. The 189-point reference comparison and 7503-point dense grid passed after the validation fixes. [Input contract](ARCHITECTURE.md#physical-solver) · [Solver tests](test/sb_distillation/cpim/solver_test.clj)
- CPIM and DGM share transport, thermodynamics, the total-pressure gradient, boundary preparation, and the shooting solver. CPIM remains the default. The DGM implementation follows theory revision `e6a744f3a66f7a58dcb99a81f7a8655fa8bdacf6` and passes the baseline solve and model selection checks. The original independent CPIM verification used revision `93c4a9e09dae96427635c2e8130a058c982b6931`. [Accepted theory](https://github.com/alexandervolkov1/sb-distillation-theory/blob/e6a744f3a66f7a58dcb99a81f7a8655fa8bdacf6/main.typ#L1156-L1364) · [Model selection tests](test/sb_distillation/solver_test.clj) · [CPIM verification study](scripts/cpim-verification/README.md)
- Independent mathematical tests verify the DGM partial-pressure equations and their relation to CPIM. Both models pass the 189-point SciPy comparison and the 7503-point dense-grid checks. DGM approaches the molecular and continuum approximations in the full boundary-value problem. The maximum relative DGM mass-flow error against SciPy is `2.509e-5` in the reference grid. [DGM model tests](test/sb_distillation/dgm/model_test.clj) · [Numerical verification and benchmarks](scripts/cpim-verification/DGM.md)
- On the historical ideal-sink grids, DGM predicts 1.115–10.541% higher Sb₄ mass flow and 1.103–9.535% shorter distillation time than CPIM. [Historical model comparison](scripts/cpim-verification/COMPARISON.md)
- Stage 29 calibrates the H₂ feed from RRG-12 setpoints and uses solid Sb equilibrium at 510 °C as the main outlet condition. The ideal sink remains an available boundary condition, with the original fixtures preserved. The pure Sb₄ analytical solution now accepts finite outlet pressure. [Current theory](https://github.com/alexandervolkov1/sb-distillation-theory/blob/ac0da3d43161de00beb948d6ff93ccb9b9f51a52/main.typ) · [Stage 29 study](scripts/cpim-verification/STAGE-29.md)
- The eight updated Clay maps use the common analytical solution at 0% and binary solves at 10, 20 and 30%. Stage 29 repeats the 189-point-per-model comparison against SciPy and verifies convergence and pressure admissibility at all 15,006 binary map points. Only positive multiples of five days receive contour labels. [Notebook](notebooks/sb_distillation/analysis.clj) · [Map verification](scripts/time-maps/README.md)
- Stage 30 reduces RK4 and local-transport allocation and adds ordered, configurable grid concurrency. It preserves the Stage 29 scalar results and control profiles. The benchmark and JFR report document the measured effects and the decision to keep complete shooting trial profiles. [Stage 30 report](scripts/performance/STAGE-30.md)

## Next steps

- Compare predictions with measured antimony transfer rates and uncertainty estimates when suitable data become available.

## Deferred

- Discuss the Stage 29 results before starting additional receiver or impurity modeling.
- Revisit a relative shooting tolerance and recovery from failed upper trials if future operating ranges require them.

## Open decisions

- Confirm the inlet saturation-pressure correlation, its temperature range, and the trap conductance and throughput calibration.
- Confirm the provisional 293.15 K hydrogen-flow reference temperature and the interpretation of vacuum-gauge readings.
- Assess the solid-coating equilibrium assumption and possible thermomolecular pressure difference. The 600/560 °C cleaning regime needs its own receiver boundary condition.
- Justify the effective Sb₄ collision diameter and decide how to assess sensitivity of the transfer rate to uncertain transport inputs.
- Select operating conditions and measurements for experimental validation. Validation remains open.
