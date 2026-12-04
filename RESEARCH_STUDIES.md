# Coupled research studies

Current normalization: new coupled commands default to `physical_v1`. Historical
study manifests explicitly retain `legacy_half_energy`. Use
`studies/physical_baseline.json` (10 s) or `studies/physical_100s.json` (100 s)
for the corrected baseline. See new/PHYSICAL_NORMALIZATION.md before combining
old and corrected datasets; successful legacy tests did not verify physical
surface-energy normalization.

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
and `parameters`. Swept physical keys are temperature_C, diffusivity_factor, wall_energy_J_m2
and recess_nm (0–20 nm in the present phase domain). Other physical parameters are deliberately rejected rather
than silently ignored. The current design uses two-way driving explicitly;
`common.driving_mode` can select frozen or none for controlled comparisons.
One-way production functionality in run_model.py run remains available.

Geometry sweeps beyond recess, alternative materials, arbitrary surface energy
and tabulated material properties are not supported by this study slice. The underlying mechanics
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


## Controlled mobility and wall-energy results

`studies/mobility_wall_screen.json` runs one-factor-at-a-time 10 s cases at
250 C on the surface-focused mesh. `studies/mobility_time_scaling.json` supplies
a 20 s half-mobility control with all time steps/output intervals doubled.
These bracket values are hypotheses for sensitivity, not measured uncertainty.

```sh
python run_study.py --design studies/mobility_wall_screen.json --output runs/NEW_MOBILITY_WALL_STUDY
python run_study.py --design studies/mobility_time_scaling.json --output runs/NEW_SCALING_STUDY
python new/review_mobility_wall.py runs/NEW_MOBILITY_WALL_STUDY runs/NEW_SCALING_STUDY/cases/scaled_baseline --output runs/NEW_REVIEW
```

The review command requires NumPy and Matplotlib. It checks that only the intended
parameter changes, verifies common thermal initialization and numerical balances,
and tests the rate-rescaling identity before marking the report passed. The
completed review is runs/mobility_wall_review_20261112; no rerun is required.

The rate-rescaling identity applies only while temperature, wall energy,
geometry, all other material constants and rate-independent history assumptions
remain fixed. It does not validate actual Cu kinetics and must not be carried
over automatically to thermal ramps, creep, contact or other timed physics.


## Initial recess sweep

The native pipeline now carries `recess_nm` consistently through material
geometry, mesh rows, initial thermal solve, phase initialization, energy-transfer
support, conservative graph maps and metadata. Default remains 3.5 nm. The
native study wrapper admits 0–20 nm; this is a computational scope limit, not a
validated manufacturing range. Zero recess needs positive headroom sufficient
for the occupancy smoothing band (the coupled default is 50 nm). Archived ANSYS
input remains restricted to its 3.5 nm geometry rather than being silently reused.

```sh
python run_study.py --design studies/recess_screen.json --output runs/NEW_RECESS_STUDY
python new/review_recess_study.py runs/NEW_RECESS_STUDY
```

Or pass `--recess-nm 7` to `run_model.py coupled`. The completed example is
runs/recess_screen_20261112: 1, 3.5 and 7 nm recess at 250 C for 10 s. The review
checks analytical initial Cu volume, finite contours and mass/energy balance.
The default 3.5 nm result matches the pre-change 10 s run to 1.1e-11 in phase;
a separate zero-recess run and native energy-support tests pass.

Final contour heights relative to the INITIAL thermally displaced dielectric
edge are exported as explicitly named diagnostics. The reference does not move
with subsequent FEA. A positive height is not a simulated contact event: there
is no opposing pad or contact law. Mass is conserved within each case; different
recess cases intentionally have different initial Cu volumes.
