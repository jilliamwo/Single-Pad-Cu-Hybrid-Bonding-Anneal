# Research decision log

## 2026-11-12 — Milestone-driven development

- Existing FEA and integration are sufficient for scoped parameter exploration.
  Do not rebuild them or infer full physical validation from successful runs.
- Move to a coupled study runner. First supported physical controls: temperature,
  diffusion multiplier and wall energy. Retain existing defaults and equations.
- Temperature changes uniform thermal strain and existing Arrhenius kinetics.
  E, nu, CTE, hardening and surface energy remain their current constant values;
  this is a documented approximation, not temperature-dependent material data.
- Keep initial thermo-mechanical displacement, phase contour evolution, and
  mass-equivalent reference graph changes separate. Never add them and label the
  result a validated deformed/contact surface.
- Use 30x66 surface-focused phase cells and small existing mechanics for studies.
  No new mesh/calibration campaign is required for workflow implementation.
- Parameter sweeps are sensitivity studies, not a validation of temperature
  response, contact or bonding. Geometry/material generalization is a later slice.


## 2026-11-12 — First study delivered

- All three temperature cases complete with finite morphology diagnostics and
  passing numerical balances. Default coupled regression passes unchanged.
- Zero diffusion leaves phase unchanged although the thermal initialization
  deforms the pad. This checks separation of thermal and phase evolution.
- Preserve the parameter values and do not infer temperature-dependent E/CTE or
  validated kinetics from these results. Proceed to a controlled physical-parameter
  sensitivity study, not another calibration or mesh campaign.


## 2026-11-12 — Controlled parameter results accepted provisionally

- No parameters were fitted or defaults changed. All six simulations passed
  conservation and incremental-energy acceptance on the surface-focused mesh.
- Rate-rescaling matched to floating-point precision. For the current isothermal
  rate-independent model, mobility is a trajectory clock control; do not treat
  it as a separately identifiable equilibrium-shape parameter.
- Wall-energy brackets change the profile more than the chosen factor-two
  mobility brackets at 10 s. This conclusion is specific to these ranges and
  outputs, not a universal sensitivity ranking or physical validation.
- Proceed to consistent recess-depth parameterization; do not reopen calibration
  without experimental/ANSYS evidence and a specific hypothesis.


## 2026-11-12 — Recess is the first supported geometric study variable

- Recess modifies initial Cu height and volume; nominal pad/dielectric dimensions
  and material parameters are unchanged. Preserve 3.5 nm as default.
- Replace native transfer's hard-coded Cu-top cutoff with the same geometry
  object used by FEA. Archived ANSYS cases do not inherit the new recess option.
- Scope native phase workflows to recess 0–20 nm pending other domain changes.
- Report relative contour height against a named frozen dielectric reference;
  do not infer contact or closure from positive height.
- The three-case study passes numerical gates; proceed to radius parameterization
  rather than fitting recess-dependent material constants.
