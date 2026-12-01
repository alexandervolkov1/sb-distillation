# Stage 29. RRG-12 calibration and equilibrium receiver

The main experiment uses the RRG-12 setpoint as the primary H₂ input. The reference volume flow is the nitrogen full scale of 0.9 L/h multiplied by 1.01 and the setpoint fraction. It is converted to m³/s and then to mol/s using 101325 Pa and 293.15 K. The reference temperature is provisional. The gauge readings stay fixed at each setpoint and are used without a gas correction. The trap pressure drop is zero. [Manufacturer's correction factors](https://eltochpribor.ru/upload/E02_koef_rrg_2024.pdf)

| Setpoint, % | Reference H₂ flow, ml/h | H₂ flow, mol/s | Measured pressure, Torr |
|---:|---:|---:|---:|
| 10 | 90.90 | 1.049673e-6 | 0.02010 |
| 15 | 136.35 | 1.574509e-6 | 0.02870 |
| 20 | 181.80 | 2.099345e-6 | 0.03680 |
| 25 | 227.25 | 2.624182e-6 | 0.04465 |
| 30 | 272.70 | 3.149018e-6 | 0.05110 |

The solid Sb vapor-pressure correlation gives an outlet Sb₄ partial pressure of 0.349855511 Pa at 510 °C. This assumes a solid Sb coating and fast surface exchange. The thermomolecular pressure difference is omitted. The 600/560 °C preliminary cleaning regime without visible deposit requires its own boundary condition. The inlet liquid Sb correlation is extrapolated below its fit range. Numerical verification measures agreement between methods and formulas. Experimental transfer-rate validation remains open. [Theory at ac0da3d](https://github.com/alexandervolkov1/sb-distillation-theory/blob/ac0da3d43161de00beb948d6ff93ccb9b9f51a52/main.typ#L104-L250)

## Control case

The source is at 700 °C, the tube inner diameter is 10 mm and its length is 0.5 m. The initial Sb mass is 0.5 kg. At 20% RRG, scenario A uses the historical 200 ml/h and an ideal sink, B uses 181.8 ml/h and an ideal sink, and C uses 181.8 ml/h and the 510 °C equilibrium pressure. The pressures shown are from the Clojure solves at the default tolerances. The exact inlet saturation pressure is 64.24681995 Pa.

| Model | Scenario | H₂ flow, mol/s | Sb mass flow, kg/s | Time, days | Inlet Sb₄, Pa | Inlet H₂, Pa | Outlet Sb₄, Pa | Outlet H₂, Pa | Total outlet, Pa |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| CPIM | A | 2.309511e-6 | 2.199034e-6 | 2.631627 | 64.247222 | 24.999922 | 0 | 4.906263 | 4.906263 |
| CPIM | B | 2.099345e-6 | 2.151041e-6 | 2.690342 | 64.247526 | 23.108870 | 0 | 4.906263 | 4.906263 |
| CPIM | C | 2.099345e-6 | 2.148935e-6 | 2.692979 | 64.246780 | 23.132790 | 0.349856 | 4.906263 | 5.256119 |
| DGM | A | 2.309511e-6 | 2.307425e-6 | 2.508006 | 64.247667 | 29.974358 | 0 | 4.906263 | 4.906263 |
| DGM | B | 2.099345e-6 | 2.254653e-6 | 2.566708 | 64.246018 | 27.851456 | 0 | 4.906263 | 4.906263 |
| DGM | C | 2.099345e-6 | 2.252640e-6 | 2.569002 | 64.246803 | 27.877119 | 0.349856 | 4.906263 | 5.256119 |

| Model | Change | Sb mass flow, % | Time, % |
|---|---|---:|---:|
| CPIM | A → B | −2.1825 | +2.2312 |
| CPIM | B → C | −0.0979 | +0.0980 |
| CPIM | A → C | −2.2782 | +2.3314 |
| DGM | A → B | −2.2870 | +2.3406 |
| DGM | B → C | −0.0893 | +0.0894 |
| DGM | A → C | −2.3743 | +2.4320 |

At 0% the common analytical pure Sb₄ case has zero H₂ flow and zero H₂ pressure at both ends. The inlet Sb₄ pressure is 64.24681995 Pa. A and B give 1.610972e-6 kg/s and 3.592263 days with zero outlet pressure. C gives 1.608669e-6 kg/s and 3.597407 days with 0.349856 Pa at the outlet. The mass flow decreases by 0.1430% and the time increases by 0.1432%.

## Relative mass-flow changes across the grid

Each binary row covers 7,503 equally weighted points per model at the same setpoints and gauge pressures, from 680 to 720 °C by 1 °C and 6 to 12 mm by 0.1 mm. Each pure row covers 2,501 points. Changes are relative to the first scenario in each pair.

| Model or case | Change | Minimum, % | Maximum, % | Mean, % |
|---|---|---:|---:|---:|
| CPIM | A → B | −4.1175 | −0.6574 | −2.4808 |
| CPIM | B → C | −0.1812 | −0.0319 | −0.0879 |
| CPIM | A → C | −4.1661 | −0.7313 | −2.5666 |
| DGM | A → B | −3.9212 | −0.7456 | −2.5219 |
| DGM | B → C | −0.1721 | −0.0306 | −0.0831 |
| DGM | A → C | −3.9688 | −0.8187 | −2.6030 |
| Pure Sb₄ | A → B | 0 | 0 | 0 |
| Pure Sb₄ | B → C and A → C | −0.3293 | −0.0742 | −0.1648 |

## Numerical verification

`clojure -M:test` passed 104 tests and 2,031 assertions. Regenerating both ideal-sink fixtures with the updated Python reference reproduced the committed fixture content. The added coverage checks all five setpoint conversions, the receiver correlation, total and partial outlet pressures, prescribed molar feed, the molecular trial scale, legacy and pure-vapor limits, both binary profiles, and cache invalidation.

The independent Python solve integrates total pressure and Sb₄ mole fraction with SciPy DOP853 and shoots with Brent's method. The former 189-point mesh per model uses 5 °C and 1 mm spacing at 10, 20 and 30%, with pressure checked at 11 axial stations. The SciPy settings remain `(rtol, atol_p, xtol_N1) = (2e-11, 2e-12 Pa, 2e-14 mol/(m²·s))` and `(2e-13, 2e-14 Pa, 2e-16 mol/(m²·s))` for standard and tight runs. The Clojure runs keep the RK4 tolerances of 1e-8 Pa absolute and 1e-6 relative and the shooting tolerance of 1e-3 Pa absolute.

| Metric | CPIM | DGM |
|---|---:|---:|
| Reference-grid Clojure solves | 189/189 | 189/189 |
| Max relative SciPy flux refinement difference | 2.19e-12 | 1.84e-12 |
| Max SciPy refinement difference at stations, Sb₄ / H₂, Pa | 1.47e-9 / 1.34e-9 | 2.57e-9 / 2.42e-9 |
| Max relative Clojure mass-flow error vs tight SciPy | 2.616e-5 | 2.741e-5 |
| Max Clojure pressure error at stations, Sb₄ / H₂, Pa | 9.972e-4 / 1.195e-4 | 9.919e-4 / 1.514e-4 |
| Dense-grid solves | 7,503/7,503 | 7,503/7,503 |
| Max dense-grid absolute inlet residual, Pa | 9.99970e-4 | 9.99911e-4 |

Every dense-grid profile reached the inlet, started at both prescribed outlet pressures, maintained strictly ordered coordinates and had nonnegative partial pressures at every accepted node. The pure condition `p_in > p_out` holds at all source temperatures. At the same three refinement cases used in the original study, tightening RK4 to 1e-12 Pa absolute and 1e-10 relative and shooting to 1e-9 Pa reduced the largest relative flux error to 1.31e-10 for CPIM and 1.66e-10 for DGM. The ideal-sink synthetic transport-limit checks also passed.

## Maps and rendering

The maps display the following time ranges for 0.5 kg of Sb. Every minimum is at 720 °C and 12 mm and every maximum is at 680 °C and 6 mm.

| Setpoint, % | Reference H₂ flow, ml/h | CPIM, days | DGM, days |
|---:|---:|---:|---:|
| 0 | 0 | 1.08736–38.26525 | 1.08736–38.26525 |
| 10 | 90.9 | 1.02156–18.61086 | 1.01118–16.81262 |
| 20 | 181.8 | 0.96827–14.17202 | 0.95213–12.96011 |
| 30 | 272.7 | 0.92367–11.94866 | 0.90426–11.02080 |

The browser check and screenshots covered all eight maps, 20,008 cells, the common log scale, the 20% DGM tooltip and the 1440 px and 390 px layouts. Contours draw all levels in the panel range. Only multiples of five days are eligible for text labels, with the original spacing and edge checks. The largest displacement against local 0.01 mm contour refinement was 0.0001882 mm.

On Windows with a Ryzen 5 6600H and Temurin 25.0.4.1, the fresh calculation took 388.73 s for all 15,006 binary solves and 2,501 analytical calculations. The fresh HTML command took 408.32 s including startup and serialization. Verification jobs ran alongside the calculation. The cached HTML command took 14.17 s including startup and rendering. Clay reported 1.98 s for notebook evaluation in that run.

## Reproduction

Run from the software repository root with SciPy and NumPy installed. The `--equilibrium-receiver` option selects Stage 29. The default reference and fixture commands continue to use the original ideal sink.

```powershell
clojure -M:test
New-Item -ItemType Directory -Force target/stage29 | Out-Null
foreach ($model in 'cpim', 'dgm') {
  python -X utf8 scripts/cpim-verification/reference.py --model $model --equilibrium-receiver --study "target/stage29/$model-reference.edn"
  clojure -M scripts/cpim-verification/study.clj "target/stage29/$model-reference.edn" "target/stage29/$model-pressures.csv" --model $model --equilibrium-receiver --full-grid --dense-csv "target/stage29/$model-dense.csv"
  python -X utf8 scripts/cpim-verification/reference.py --model $model --equilibrium-receiver --pressures "target/stage29/$model-pressures.csv"
}
clojure -M:clay -r notebooks/sb_distillation/analysis.clj
clojure -M scripts/cpim-verification/compare-stage29.clj
clojure -M scripts/time-maps/check.clj
python -X utf8 scripts/time-maps/check_browser.py target/clay/sb_distillation.analysis.html target/clay/stage29-screenshots
```

The comparison command computes or reuses the A and B grids and reuses the notebook's C grid. Run `typst compile --font-path .\fonts main.typ` from the theory repository to reproduce the PDF. Stage 29 was compiled with Typst 0.15.1.
