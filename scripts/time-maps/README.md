# Distillation-time map checks

Run the notebook and the automated suite from the repository root.

```powershell
clojure -M:test
clojure -M:clay -r notebooks/sb_distillation/analysis.clj
```

The notebook writes `target/clay/sb_distillation.analysis.html`. The first render for a study and calculation revision runs 15,006 binary solves and 2,501 analytical pure Sb₄ calculations. Subsequent renders reuse the scalar cache in `target/distillation-maps/`. The key covers the operating conditions, grid, transport parameters, solver options, Clojure version, and sources used by the calculation. Changes to the notebook presentation and contour styling reuse the calculated data. To time a fresh calculation without deleting the notebook's cache, use a new directory under `target/`.

```powershell
clojure -M -e "(require '[sb-distillation.experiments.time-grid :as g]) (prn (select-keys (g/cached-grid g/default-study `"target/distillation-maps-timing`") [:calculation-seconds]))"
Measure-Command { clojure -M:clay -r notebooks/sb_distillation/analysis.clj | Out-Host }
```

## Data and contours

Generate `cpim-dense.csv` and `dgm-dense.csv` under `target/stage29/` using the [Stage 29 verification commands](../cpim-verification/STAGE-29.md#reproduction). Compare the map data and run the contour refinement from the repository root.

```powershell
clojure -M scripts/time-maps/check.clj
```

All 15,006 binary values of mass flow and elapsed time match the Stage 29 dense-grid verification data exactly. The two pure-vapor panels have identical data. The map grid has 2,501 distinct coordinates per panel. The checks exercise cache key changes for regulator calibration, reference conditions, gauge readings, receiver temperature, trap drop, geometry and solver tolerances.

The refinement checks three contours per map in cool and narrow, central, and hot and wide regions. It also checks the one-day contour wherever it crosses a map. At each of those 28 sections, it recalculates a local 0.01 mm diameter grid at a temperature between the main grid rows. It compares the interpolated level crossing with the main plot. The largest measured displacement is 0.0001882 mm, about 0.19% of one diameter grid interval. The plotted range is 0.9042555–38.2652460 days, so the 6, 12, and 18 hour levels fall outside every map. All configured levels within each panel's range are drawn. Text labels appear only at eligible multiples of five days.

## Browser check

With Microsoft Edge available, install Playwright in a Python environment and run the check against the generated HTML. Python is only used for this optional browser check and the independent reference generation.

```powershell
python -m pip install playwright
python -X utf8 scripts/time-maps/check_browser.py target/clay/sb_distillation.analysis.html target/clay/screenshots
```

The check opens the HTML in Edge and inspects the rendered charts, common logarithmic scale, physical legend labels, contour levels, selectable point tooltip, and embedded Old Standard font. It verifies that neither the 1440 px layout nor the 390 px layout overflows, each chart renders 2,501 cells, and the zero-feed panels have the same rendered colors. It checks for visible source code and JavaScript or Vega warnings and errors. The output directory contains the full notebook, an overview of all eight maps, a tooltip example, and the stacked mobile pair.

On Windows with an AMD Ryzen 5 6600H, the Stage 29 fresh grid calculation took 388.73 s while running alongside verification work. This excludes cache-file serialization. The full HTML command took 408.32 s on a cache miss and 14.17 s on a cache hit, including JVM startup and HTML generation. [Stage 29 timing](../cpim-verification/STAGE-29.md#maps-and-rendering)
