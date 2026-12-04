# Coupled research studies

## Run and inspect

```sh
conda activate fenicsx-env
python run_study.py --design studies/temperature_screen.json --output "runs/temperature_screen_$(date +%Y%m%d_%H%M%S)"
```

The example design specifies three 5 s isothermal cases (200/250/300 C), with
identical 30x66 surface-focused phase cells and the existing small mechanics
mesh. Each case has its own browser playback, ParaView fields and analysis.zip.
The study directory has design.json, summary.csv, results.json, status.json and
a combined analysis.zip. Choose a new output directory; failed cases are marked
explicitly and the command returns failure if any case fails.

In a Python environment with NumPy and Matplotlib:

```sh
python new/review_research_study.py runs/YOUR_STUDY_DIRECTORY
```

Open study_overview.png and REVIEW.md. The completed example is
runs/temperature_screen_20261112. No additional run is needed for that example.

## Supported scope and manifest

`common` contains run controls shared by all cases; each case has a unique name
and `parameters`. Swept physical keys are temperature_C, diffusivity_factor and
wall_energy_J_m2. Other physical parameters are deliberately rejected rather
than silently ignored. The current design uses two-way driving explicitly;
`common.driving_mode` can select frozen or none for controlled comparisons.
One-way production functionality in run_model.py run remains available.

Geometry/material sweeps, arbitrary surface energy and tabulated material
properties are not supported by this study slice. The underlying mechanics
factories/calibration utilities are reusable when that scope is added.

## Physics and numerical formulation

Mechanics uses axisymmetric strain (including ur/r hoop strain), quasi-static
force balance and sigma = C:(epsilon - epsilon_p - alpha*(T-Tref)*I). The base
and annulus are dielectric; Cu may evolve in its column. Axis ur=0, bottom ur=uz=0,
outer ur=0; remaining boundaries are natural traction boundaries. Initial
thermal loading uses numerical load increments, not a transient heat equation.

The existing CH equations conserve phase mass with a degenerate surface mobility
and interface/wall potential. The kinetic coefficient uses the existing Arrhenius
law and configured diffusivity multiplier. The outer Cu wall carries the
configured wall-energy contribution; phase mass has natural no-flux conditions.
Equations and normalization remain in new/phase_field_solver.py and
new/phase_energy.py. No governing equation was changed for these sweeps.

The optional two-way force is the discrete derivative of incremental mechanical
energy, transferred through conservative geometry and transpose maps. Acceptance
checks stored energy plus plastic dissipation. See new/VARIATIONAL_COUPLING.md
for the formulation and explicit local spatial-history assumption. Frozen/no-force
controls use their own driving potentials, not a false full-energy criterion.

## Outputs and interpretation

- initial_thermomechanical_surface.csv: constrained initial Cu uz, in nm. This
  includes elastic/plastic constraint response, not free expansion alone.
- phase_contour_history.csv: phi=0.5 contour in phase coordinates, z origin at
  Cu bottom, and change from the initial diffuse contour. This is the surface
  morphology diagnostic; sampling returns missing values if no crossing exists.
- geometry_history.csv: mass-equivalent reference graph used by mechanics.
  It is not the phi contour or a displaced physical contact surface.
- mechanics_initial/final.xdmf and H5: physical displacement (m), stress (Pa),
  elastic energy density (J/m³). Mesh coordinates remain normalized by 500 nm.
- research_metadata.json: actual temperature, reference, kinetics, material
  constants, and coordinate/interpretation notes.

Do not sum these different surface/displacement outputs and call the result a
validated bonded geometry. The study summary rejects missing final contours.
Maximum positive contour change is reported separately from maximum absolute
contour height; no contact or bonded-area threshold is applied.

## Verification gates and evidence

1. Preserved default solution: validate_driving_controls.py compares the default
   two-way phase result with the saved pre-change benchmark (absolute 1e-10
   nodal tolerance) and checks fixed/zero-force behavior.
2. Physical control routing: validate_research_controls.py checks 300 C in phase
   and native mechanics metadata, wall-energy override, zero kinetic coefficient
   and unchanged phase with zero diffusion (1e-10 nodal tolerance), plus exports.
3. Executed study: complete target time, finite contours, mass drift <1e-10 and
   stored-energy/dissipation acceptance for every case. Current cases use the
   same 27-step grid. Unsupported geometry parameters are rejected.

Passing these gates permits provisional use of the workflow; it is not physical
validation. Existing analytical mechanics/transfer/J2 tests are reused rather
than recalibrated. Reopen them only if integration exposes a specific failure.

## Assumptions and next step

Cu/SiO2 E, nu, alpha, yield/hardening and surface energy stay fixed at existing
values across temperature. Only thermal loading and Arrhenius phase kinetics
respond to temperature. No alpha(T) curve is invented. The 22 C stress-free
reference is unverified; temperature-response calibration, local-history
transport, smoothing and spatial accuracy remain nonblocking uncertainties for
scoped sensitivity studies, but limit quantitative physical conclusions.

Next highest-value task: use this runner to separate mobility and wall-energy
effects at fixed temperature on the improved mesh. After that, extend one
geometry parameter consistently across FEA, phase coordinates, transfer and
visualization. Contact, bond closure and thermal ramps remain later milestones.
