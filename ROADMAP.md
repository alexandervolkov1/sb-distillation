# Development roadmap

## Current state

- The steady tube model supports binary Sb₄–H₂ transport with CPIM and DGM and an exact pure Sb₄ solution. The experiment uses calibrated RRG-12 settings and solid Sb equilibrium at the receiver. The ideal-sink cases remain available as numerical references. [Model and assumptions](ARCHITECTURE.md) · [Operating study](scripts/cpim-verification/STAGE-29.md)
- The shared solver uses adaptive RK4 and bisection, with automated checks for boundary inputs, transport limits, pressure admissibility and failure diagnostics. The independent SciPy verification covers 189 cases per model. The dense-grid verification covers all 15,006 binary map cases. These checks establish numerical agreement for the stated operating range. [Verification protocol](scripts/cpim-verification/STAGE-29.md#reproduction)
- Clay renders eight interactive maps from a deterministic scalar grid. The two 0% panels share the analytical solution. Grid work is configurable and parallel, and cached scalar data is independent of worker count. [Map checks](scripts/time-maps/README.md) · [Performance measurements](scripts/performance/STAGE-30.md)
- Shared physics and solver namespaces are the canonical interfaces. Historical implementations, compatibility entry points and their old regression suites are reproducible from pinned Git revisions. The active suite retains the independent CPIM and DGM fixtures and checks for current physical formulas. [Historical reproduction and cleanup](docs/STAGE-31.md)

## Next steps

- Compare predicted Sb transfer rates with measurements at matched operating points. Select a measurement protocol and quantify the uncertainty from gauge readings, temperature, flow calibration and recovered mass before using the comparison to assess the model.
- Quantify sensitivity to uncertain inputs, especially the inlet vapor pressure and the Sb₄ collision diameter. Use the existing controlled grid and independent solver to separate parameter sensitivity from numerical error.
- Review the cleanup branch and the proposed one-line change to the example link in `AGENTS.md`. [Proposed documentation change](docs/STAGE-31.md#proposed-agentsmd-link-update)

## Open scientific questions

- Confirm the inlet liquid vapor-pressure correlation in the operating range below the fit interval and assess the effective solid Sb receiver pressure.
- Confirm the provisional 293.15 K hydrogen-flow reference temperature and determine how the vacuum gauge responds to the gas mixture. Determine whether the trap pressure drop needs measurement and calibration.
- Justify the effective Sb₄ collision diameter and assess uncertainty in binary diffusion and the pure and mixture viscosities.
- Assess when the solid-coating equilibrium assumption is valid and whether the thermomolecular pressure difference is significant. The 600/560 °C cleaning regime needs a separate receiver boundary condition.
- Obtain matched transfer-rate observations before drawing experimental conclusions from agreement between CPIM, DGM and SciPy.

## Deferred

- Discuss the receiver geometry, thermal conditions and surface exchange with the user before developing deposition or impurity models.
- Revisit relative shooting tolerances and recovery from failed upper trials if future operating ranges require them. Keep changes to the numerical method separate from changes to the physical model.
