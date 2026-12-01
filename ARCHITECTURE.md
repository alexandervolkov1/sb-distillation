# Project architecture

The mathematical reference for binary transport and pure Sb₄ is the Typst report at revision `ac0da3d43161de00beb948d6ff93ccb9b9f51a52`. The original independent CPIM verification used revision `93c4a9e09dae96427635c2e8130a058c982b6931` and the independent DGM verification used revision `e6a744f3a66f7a58dcb99a81f7a8655fa8bdacf6`. [Current theory][theory] · [Original CPIM theory][cpim-theory] · [CPIM verification study][verification] · [DGM verification study][dgm-verification] · [Stage 29 study][stage-29]

## Physical problem

The apparatus carries antimony vapor from a heated source ampoule through a heated quartz tube to a receiving ampoule in a continuous H₂ stream. The receiver connects through a trap to a vacuum pump, with a gauge downstream of the trap. The current goal is the tube transfer rate. A later model will address spatial deposition inside the receiver.

The model assumes steady, one-dimensional transport with cross-section averages in a straight circular tube at the uniform source temperature. The ideal gas contains only Sb₄ and H₂. Equilibrium with liquid antimony sets inlet saturation, and evaporation is assumed fast enough to sustain it. Fast surface exchange with a solid Sb coating sets the equilibrium Sb₄ outlet pressure in the main study. The model omits the thermomolecular pressure difference between the hot tube and receiver. The 600/560 °C preliminary vacuum cleaning condition without visible deposit is outside this equilibrium assumption. Both component flows are conserved in the tube, with wall deposition and chemical reactions excluded. The regulator fixes H₂ molar flow, the trap has constant effective conductance, and other line resistances are neglected. Experimental validation remains open. [Problem statement and assumptions][assumptions]

## Mathematical model

Young and Todd's Cylindrical Pore Interpolation Model (CPIM) links two capillary transport limits. At small Knudsen numbers, Maxwell–Stefan mutual diffusion describes relative species motion and the pressure gradient drives laminar viscous flow. Unequal tangential momentum transfer causes diffusion slip at the stationary wall, with equal diffuse reflection coefficients for both species. The continuum limit neglects viscous slip. At large Knudsen numbers, molecule–wall collisions dominate, and each partial-pressure gradient drives its species' Knudsen flux with fully diffuse reflection. [Limiting regimes][limits] · [Young and Todd (2005)][young-todd]

CPIM interpolates composition and total-pressure transport separately. Bosanquet reciprocal addition combines mutual diffusivity `D_12` and each Knudsen diffusivity `D_{K,i}` into the effective species coefficient `𝒟_i`. Reciprocal addition of the continuum and molecular resistances `A_C` and `A_K` gives `A`. The pressure gradient uses `A` and the species fluxes weighted by the square roots of their molar masses. The interpolation reproduces the two limits and gives an approximation in the transition region. [Interpolation and final equations][interpolation]

DGM (Dusty Gas Model) combines Knudsen transport, Maxwell–Stefan mutual diffusion, and a viscous term for each component. For the single circular tube the porosity and tortuosity are one, and the viscous permeability is `B_0 = d²/32`. The viscous term in each partial-pressure derivative is `-β_i G`, where `G = dp/dz` and `β_i = x_i p B_0/(μ D_{K,i})`. Summing the two equations produces the same `G` as CPIM at equal local states and fluxes. Each model distributes that gradient differently between the partial pressures, so its composition profile and shooting solution can differ. [DGM derivation][dgm-theory]

The independent coordinate `z` increases from source (`0`) to receiver (`L`). Two first-order ODEs govern `p_1(z), p_2(z)`, with index 1 for Sb₄ and 2 for H₂, `p = p_1 + p_2`, and `x_i = p_i/p`. The constant tube-frame fluxes `N_i` use mol/(m²·s), positive toward the receiver. Hydrogen flux `N_2` follows from the regulator's reference volumetric flow, pressure and temperature, and tube area `S`. The unknowns are `N_1` and the pressure profiles, including inlet H₂ pressure. [Boundary conditions and unknowns][boundaries]

The inlet imposes `p_1(0) = p_{1,sat}(T_s)`. The outlet has prescribed `p_1(L) = p_{1,out}` and `p_2(L) = p_g + Δp_trap`. Total outlet pressure is their sum. The experiment sets `p_{1,out}` from solid Sb saturation at 783.15 K and uses the gauge measurements directly with zero trap drop. The ideal sink is the special case `p_{1,out} = 0`. The shooting method integrates backward from the two known outlet pressures for each trial `N_1 ≥ 0` and seeks a sign-bracketed root of `F(N_1) = p_1(0; N_1) - p_{1,sat}(T_s)`. The implementation checks physical admissibility along the tube and tests the inlet residual against an absolute tolerance. Antimony mass flow is `M_1 N_1 S` in kg/s. The profiles also give total pressure and composition along the tube. [Shooting, checks, and mass flow][numerics]

For pure Sb₄, CPIM and DGM both reduce to a single equation with `p_1(0) = p_{1,sat}(T_s)` and prescribed `p_1(L)`. Its exact flux follows by integrating the sum of the Knudsen and pressure-dependent viscous transport terms between the two pressures. The zero-feed maps use this solution with equilibrium Sb₄ outlet pressure and zero H₂ pressure. A zero H₂ feed with positive residual H₂ pressure remains a binary boundary-value problem. [Pure-vapor derivation][pure-theory]

The Knudsen diffusivities, hard-sphere Chapman–Enskog factor `K_12 = p D_12`, and pure-component viscosities are constant along the tube. Sb₄ viscosity uses hard spheres and H₂ viscosity uses Sutherland's correlation. Local pressure sets `D_12` and local composition sets Wilke mixture viscosity. The provisional 0.600 nm Sb₄ collision diameter affects Sb₄ viscosity and binary diffusion through inverse-square factors, with diffusion using the mean collision diameter. Hard-sphere and Sutherland approximations also contribute uncertainty. [Transport coefficients, uncertainties, and SI units][coefficients]

## Software architecture

- `sb-distillation-theory` owns the physical theory and mathematical definitions. `src/` holds the Clojure model and numerical code, `test/` holds automated checks, and `notebooks/` holds Clay experiments and visualization.
- `sb-distillation.physics.transport` implements the transport coefficients in SI. `default-parameters` supplies the physical constants, species molar masses and collision diameters, and H₂ Sutherland parameters. Functions receive the parameters and operating inputs explicitly. [Shared transport][transport]

| Shared transport function | Quantity and dependencies |
| --- | --- |
| `knudsen-diffusivity` | `D_{K,i}` in m²/s from gas constant, temperature, tube inner diameter, and species molar mass. |
| `binary-diffusivity-factor` | `K_12` in Pa·m²/s from temperature, molecular reduced mass, and mean collision diameter. |
| `binary-diffusivity` | `D_12` in m²/s from `K_12` and local total pressure. |
| `sb4-viscosity` | `μ_1` in Pa·s from temperature and hard-sphere Sb₄ parameters. |
| `h2-viscosity` | `μ_2` in Pa·s from temperature and Sutherland parameters. |
| `wilke-interaction-factor` | Dimensionless `Φ_ij` from ordered viscosities and molar masses. |
| `mixture-viscosity` | `μ` in Pa·s from mole fractions, pure viscosities, and cross interaction factors. |

- `sb-distillation.physics.common` prepares `RT`, diameter, square roots of molar masses, `D_{K,i}`, `K_12`, pure viscosities, Wilke factors, and `A_K` once per tube setup. Its local calculation uses partial pressures to obtain `p`, mole fractions, mixture viscosity, `1/A_C`, and `A`. Both model gradients consume those values through an immutable fixed-field object and obtain `G` from `total-pressure-gradient`. The diagnostic `local-coefficients` functions return maps. [Shared tube physics][physics]
- `sb-distillation.cpim.model` computes Bosanquet effective diffusivities and uses them in the CPIM partial-pressure equations. [CPIM model][model]
- `sb-distillation.dgm.model` adds `B_0` to the shared coefficient map once per DGM solve. Its right-hand side uses the shared local coefficients, binary diffusivity, and total-pressure gradient to compute the DGM partial-pressure derivatives. Both models return `[dp_1/dz dp_2/dz]` in the direction of increasing `z`. [DGM model][dgm-model]
- `sb-distillation.physics.pure-vapor/molar-flux` implements the closed-form pure Sb₄ solution using the shared Knudsen diffusivity, Sb₄ viscosity, saturation pressure, and permeability. Independent reference values and limit tests check the flux, and tests of both model right-hand sides check the pure-component reduction. [Pure-vapor source][pure-vapor] · [Pure-vapor tests][pure-tests]

### Numerical core

The numerical namespaces operate on caller-supplied functions. The physical solver uses them to integrate the selected tube model and find the inlet saturation residual's root. [Development roadmap](ROADMAP.md)

**`sb-distillation.numerics.ode`** integrates vector initial-value problems in either direction using adaptive classical RK4. The caller supplies `f(z, state)` and can supply a `valid-state?` predicate. States are checked before each RHS evaluation and at the end of each RK4 step. Derivative vectors must match the state dimension. [ODE source][ode] · [ODE tests][ode-tests]

- `rk4-step` advances one signed step. `rk4-step-doubling` compares one full step with two half steps and returns the fine state as `:state` and the signed Richardson correction `(fine - coarse)/15` as `:error`.
- `normalized-error` takes the largest componentwise ratio of the absolute correction to `abs-tol + rel-tol * max(|initial|, |fine|)`. `next-step-size` scales the signed step by a bounded factor based on `safety * E^(-1/5)`, using the maximum growth factor at zero error.
- `attempt-step` accepts the fine state at finite normalized error `E <= 1`. Its map reports `:accepted` with `:state` and `:error`, or `:rejected` with `:reason`. Excessive error includes the error estimate. Invalid states and nonfinite derivatives include stage data in `:details`. Nonfinite error also rejects the trial. Invalid derivative shape and unexpected RHS exceptions propagate.
- `integrate` applies `default-options` and caller overrides for tolerances, step control, and attempt limits. It returns `:status`, `:z`, `:state`, `:attempts`, and an accepted `:profile` of coordinate and state maps. Attempts include rejections. Success reaches the supplied end coordinate. Failure preserves the accepted profile and reports `:max-attempts`, `:step-too-small`, `:coordinate-stagnation`, or `:step-size-unrepresentable` in `:reason`. A step-too-small result also includes `:last-rejection`. Invalid arguments, options, or initial states throw.

`integrate` uses the displacement between representable double coordinates for each trial. A final step may be shorter than `:min-step`, and stage coordinates can coincide near the resolution limit. States and derivatives must be finite in double precision. Wider arithmetic protects the RK4 weighted increment and the error scale at extreme magnitudes. Scaling protects the Richardson subtraction when its intermediate difference overflows.

The RK4 stage assembly and local-error calculation traverse vectors by index. Two-component vectors are constructed directly using the same per-component formulas as in the general path. Arithmetic uses primitive doubles in operations that already combine with floating-point weights. [Stage 30 measurements][stage-30]

**`sb-distillation.numerics.root`** provides `bisect` for a continuous scalar residual on an ordered finite interval. An endpoint can satisfy the absolute tolerance directly. Otherwise, the endpoints must have opposite signs. Each new midpoint counts as one iteration, and endpoint values are reused. The result contains `:status`, `:x`, `:fx`, `:bracket`, and `:iterations`. A `:success` satisfies `abs(f(x)) <= f-tol`. A `:failed` result includes `:reason`. The reasons `:not-bracketed`, `:max-iterations`, and `:midpoint-stagnation` return the current endpoint with smaller absolute residual. `:non-finite-value` identifies the offending evaluation. Invalid arguments or nonnumeric residuals throw, and user exceptions propagate. [Root source][root] · [Bisection tests][root-tests]

Bisection coordinates use double precision and can exhaust the available midpoints. The residual and tolerance retain their Clojure numeric types. Comparison of two floating-point values uses the floating-point path. Mixed comparisons use exact cross products with binary floating-point operands converted to their exact values. This preserves the residual sign and tolerance comparison even outside the double range.

### Physical solver

- `sb-distillation.physics.thermodynamics` provides the liquid and solid antimony vapor-pressure correlations in Pa with Kelvin inputs. The liquid correlation supplies the inlet boundary condition. The working temperatures use its extrapolation below the 1058–1373 K fit interval. [Thermodynamics source][thermodynamics]
- `sb-distillation.solver/prepare-problem` prepares the SI boundary-value problem. A supplied `:hydrogen-molar-flow` in mol/s takes precedence over the reference volumetric inputs. The reference-volume API also returns throughput. `:sb4-outlet-pressure` in Pa defaults to zero. The solver checks input signs before conversion to finite IEEE 754 doubles and rejects nonzero inputs that round to zero. The source temperature must exceed the Antoine correlation's singularity at 152.352 K. [Solver source][solver]
- Preparation requires positive finite area, liquid saturation pressure, H₂ outlet pressure and constant transport coefficients. The total outlet pressure must be finite. Reference `RT` and throughput are computed for the reference-volume path. The H₂ flow quantities are zero at zero feed and strictly positive at positive feed. `ExceptionInfo` identifies invalid inputs by `:parameter` and failed calculations by `:quantity`.
- The solver integrates trial profiles from the receiver to the source and enforces finite, physically admissible pressure states at RK4 stages. It checks the residual at zero flux, then doubles the molecular flux estimate until a sign bracket is found. In direct distillation the estimate uses `D_{K,1}(p_1(0) - p_1(L))/(RTL)`. A failed trial stops the search with diagnostics. Each solve reuses the bracket endpoint profiles and caches subsequent trials for that call. A successful solve returns the selected profile and Sb₄ mass flow in kg/s.
- `sb-distillation.solver/solve` accepts `{:model :cpim}` or `{:model :dgm}` and defaults to CPIM. It selects the right-hand side once and passes it to `solve-with` for all trials. The returned map carries `:model` on success and failure. An unknown identifier raises `ExceptionInfo`. The previous CPIM namespaces retain their entry points and result shapes. The CPIM-specific `solve` rejects a request to select DGM. [Solver source][solver] · [CPIM compatibility API][cpim-solver]
- Both models use the default RK4 tolerances of `1e-8 Pa` absolute and `1e-6` relative and the absolute shooting tolerance of `1e-3 Pa`, with up to 32 bracketing trials and 64 bisection iterations. A relative shooting tolerance and recovery from a failed trial are deferred. [Verification study][verification]

### Computational experiments and visualization

- `sb-distillation.experiments.time-grid` owns the RRG-12 calibration and the gauge readings keyed by setpoint. It computes the reference H₂ volumetric flow from the nitrogen full scale of 0.9 L/h, the H₂ factor of 1.01, and the setpoint fraction. It converts the flow to m³/s and supplies the reference pressure of 101325 Pa and provisional temperature of 293.15 K. The experiment computes the Sb₄ outlet pressure from the receiver temperature. A nil receiver temperature selects the ideal sink. The 41 × 61 grid at 0, 10, 20 and 30% uses 15,006 binary solves and 2,501 analytical flux evaluations. [Grid source][time-grid]
- The grid uses a fixed-size executor owned by each calculation. It schedules one task per setpoint and source temperature, then assembles results in input order. The default uses the processors available to the JVM up to 12 workers. The study can override it through `:workers`, with `1` selecting the sequential path. The scalar cache in `target/distillation-maps/` hashes the numerical study inputs, solver options, Clojure version and calculation sources. Worker count is an execution parameter and is excluded from that hash. [Grid source][time-grid] · [Worker scaling][stage-30]
- `sb-distillation.visualization.time-maps` builds the eight Vega-Lite maps with one logarithmic time domain. It checks that time decreases along each axis before locating the unique level crossing along a grid row. Crossings are interpolated in log time and the paths terminate at the map boundary. The Clay notebook declares the operating conditions and displays the maps below the apparatus illustrations. [Visualization source][time-maps] · [Clay analysis notebook][notebook] · [Map verification][map-verification]

### Reference calculations and verification

- Legacy references preserve ampoule geometry, vapor pressures, conductance and Knudsen corrections, viscosity, diffusion, and pure and binary Dusty Gas Model (DGM) rates. Binary DGM uses RK4 and bisection. Some legacy APIs use °C, Torr, or g/h. The early empirical estimate sets receiver pressure by solid-Sb saturation. [Legacy code][legacy] · [Legacy units and assumptions][legacy-docs]
- The historical plot helpers prepare a Vega-Lite theme and grid layers and extract contours by interpolating the first crossing in log time. [Legacy plot helpers][plot]
- Automated tests cover all seven basic transport functions using independent references, scaling laws, and viscosity limits and symmetries. The model tests cover all seven core functions, including coefficient maps, pure-component states, flux linearity, pressure-gradient consistency, and both ODE limits at finite positive pressures. [Transport tests][cpim-tests] · [Model tests][model-tests]
- Solver and thermodynamics tests cover boundary preparation, both pressure correlations, trial and full profiles against an independent SciPy reference, and numerical failure propagation. The separate verification study compares all 189 operating points against DOP853 and Brent, studies convergence and both limiting regimes, and measures serial JVM performance. [Solver tests][solver-tests] · [Thermodynamics tests][thermodynamics-tests] · [Verification study][verification]
- DGM mathematical tests cover independent species and total gradients, the CPIM–DGM gradient difference, and both transport limits. Solver tests cover the baseline SciPy reference, model selection, failure diagnostics, and reuse of the same prepared problem. The independent numerical study compares each model against SciPy on 189 operating points and checks physical admissibility and boundary conditions on a 7503-point grid per model. [DGM model tests][dgm-tests] · [Solver tests][selection-tests] · [DGM verification study][dgm-verification]
- The dense-grid comparison quantifies the effect of model choice on mass flow and distillation time under the same conditions. A separate map check compares all displayed binary scalar results with the original dense-grid calculations and refines selected contours. [Model comparison][comparison] · [Map verification][map-verification]
- Stage 29 repeats the independent SciPy verification for the calibrated feed and equilibrium receiver, checks the dense plotting grid, and measures the two input changes separately. The ideal-sink fixtures remain in the test suite. [Stage 29 study][stage-29]
- Stage 30 benchmarks the original and optimized solvers and compares the complete scalar grid and control profiles. The independent SciPy and dense-grid checks are repeated for the optimized implementation. [Stage 30 measurements and verification][stage-30]
- Legacy tests cover geometry, saturation pressures, and four historical transport outputs. The liquid-Sb test at 700 °C checks the correlation below its 1058–1373 K Antoine fit interval. [Legacy tests][tests] · [NIST fit data][nist]

Run from the project root using the aliases in [deps.edn](deps.edn).

```powershell
clojure -M:test
clojure -M:clay -r notebooks/sb_distillation/analysis.clj
```

Clay writes `target/clay/sb_distillation.analysis.html`. [Clay configuration](clay.edn)

[theory]: https://github.com/alexandervolkov1/sb-distillation-theory/blob/ac0da3d43161de00beb948d6ff93ccb9b9f51a52/main.typ
[cpim-theory]: https://github.com/alexandervolkov1/sb-distillation-theory/blob/93c4a9e09dae96427635c2e8130a058c982b6931/main.typ
[assumptions]: https://github.com/alexandervolkov1/sb-distillation-theory/blob/ac0da3d43161de00beb948d6ff93ccb9b9f51a52/main.typ#L32-L90
[boundaries]: https://github.com/alexandervolkov1/sb-distillation-theory/blob/ac0da3d43161de00beb948d6ff93ccb9b9f51a52/main.typ#L104-L250
[limits]: https://github.com/alexandervolkov1/sb-distillation-theory/blob/ac0da3d43161de00beb948d6ff93ccb9b9f51a52/main.typ#L251-L596
[interpolation]: https://github.com/alexandervolkov1/sb-distillation-theory/blob/ac0da3d43161de00beb948d6ff93ccb9b9f51a52/main.typ#L597-L794
[numerics]: https://github.com/alexandervolkov1/sb-distillation-theory/blob/ac0da3d43161de00beb948d6ff93ccb9b9f51a52/main.typ#L795-L991
[coefficients]: https://github.com/alexandervolkov1/sb-distillation-theory/blob/ac0da3d43161de00beb948d6ff93ccb9b9f51a52/main.typ#L992-L1207
[dgm-theory]: https://github.com/alexandervolkov1/sb-distillation-theory/blob/ac0da3d43161de00beb948d6ff93ccb9b9f51a52/main.typ#L1208-L1417
[pure-theory]: https://github.com/alexandervolkov1/sb-distillation-theory/blob/ac0da3d43161de00beb948d6ff93ccb9b9f51a52/main.typ#L1418-L1459
[stage-29]: scripts/cpim-verification/STAGE-29.md
[stage-30]: scripts/performance/STAGE-30.md
[young-todd]: https://www.sciencedirect.com/science/article/pii/S0017931005004904
[transport]: src/sb_distillation/physics/transport.clj
[physics]: src/sb_distillation/physics/common.clj
[model]: src/sb_distillation/cpim/model.clj
[dgm-model]: src/sb_distillation/dgm/model.clj
[pure-vapor]: src/sb_distillation/physics/pure_vapor.clj
[pure-tests]: test/sb_distillation/physics/pure_vapor_test.clj
[time-grid]: src/sb_distillation/experiments/time_grid.clj
[time-maps]: src/sb_distillation/visualization/time_maps.clj
[map-verification]: scripts/time-maps/README.md
[solver]: src/sb_distillation/solver.clj
[cpim-solver]: src/sb_distillation/cpim/solver.clj
[thermodynamics]: src/sb_distillation/physics/thermodynamics.clj
[ode]: src/sb_distillation/numerics/ode.clj
[root]: src/sb_distillation/numerics/root.clj
[legacy]: src/sb_distillation/reference/legacy.clj
[legacy-docs]: https://github.com/alexandervolkov1/sb-distillation/blob/4784a763ff7d0c385fdeb27f44311637af7b2950/README.md#справочные-расчёты
[plot]: src/sb_distillation/reference/plot.clj
[notebook]: notebooks/sb_distillation/analysis.clj
[cpim-tests]: test/sb_distillation/cpim/transport_test.clj
[model-tests]: test/sb_distillation/cpim/model_test.clj
[dgm-tests]: test/sb_distillation/dgm/model_test.clj
[solver-tests]: test/sb_distillation/cpim/solver_test.clj
[selection-tests]: test/sb_distillation/solver_test.clj
[thermodynamics-tests]: test/sb_distillation/cpim/thermodynamics_test.clj
[verification]: scripts/cpim-verification/README.md
[dgm-verification]: scripts/cpim-verification/DGM.md
[comparison]: scripts/cpim-verification/COMPARISON.md
[ode-tests]: test/sb_distillation/numerics/ode_test.clj
[root-tests]: test/sb_distillation/numerics/root_test.clj
[tests]: test/sb_distillation_test.clj
[nist]: https://webbook.nist.gov/cgi/cbook.cgi?ID=C7440360&Mask=4
