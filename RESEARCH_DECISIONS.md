## 2026-12-04 — SiO2 / Polyimide A initial-shape contours

User selected Polyimide A. Added mirrored Cu phi=0.5 contour plots and an offline six-panel comparison at `share/cu_profile_contours.html`; original SiO2 dished/flat/protruded and Polyimide A flat cases reused. Two new Polyimide A ±3.5 nm center-offset cases passed 1 s initialization, energy and mass checks (max drift 1.75e-14); full 7000 s runs launched at `runs/polyimide_shapes_20261204`. Same 250 C, 3.5 nm rim recess and production meshes. Shapes defined before heating; fixed-rim shape changes volume. These added cases examine material/shape interaction, not the original OFAT design alone. Pending panels are labeled, never filled with surrogate results. Background worker will rebuild contours, append two PowerPoint slides, and refresh the all-in-one HTML after completion. Images supplied by user are qualitative shape references, not measured geometry or evidence of modeled curing/array erosion.

## 2026-11-24 — OFAT extension

Added and short-tested 350 °C/SiO2 and 250 °C/Diamond, both flat 3.5 nm recess. Full 7000 s extension launched at `runs/full_anneal_extension_20261124`; not yet completed. Diamond provisional isotropic E1050 GPa, nu0.1, constant 300 K CTE1.07e-6/K, sourced from Element Six 2024 handbook; see FULL_ANNEAL_SWEEP.md. After completion the worker builds `runs/full_anneal_combined_20261124` with linked cases and updated 14-case comparison figures. Original runs are preserved.

## 2026-11-24 — Full-anneal OFAT study

User priority is temperature, dielectric, initial shape and recess sweeps before opposing-pad contact. The agreed design has 12 cases: baseline + 2 temperatures + 5 dielectrics + 2 shapes + 2 recesses. Shapes are parabolic ±3.5 nm center-to-rim, fixed rim, with different initial Cu volumes. Native initial and evolving mechanics now select the same dielectric; shaped cases load their own reference occupancy before thermal initialization. Short integration checks precede full holds. See [FULL_ANNEAL_SWEEP.md](FULL_ANNEAL_SWEEP.md) for assumptions, run/resume and analysis commands. Full-sweep completion must be established from run status, not inferred from these implementation notes.

# Research decision log

## 2026-11-23 — nonlinear reference and 7000 s free-pad milestone

Implemented conservative nonlinear graph surface diffusion with full curvature
and surface metric, effective wall energy and zero flux. Verified energy-gradient
identity, dissipation, stationary cap, radial-mode decay, flat preservation,
100/200-cell reference agreement, and tighter BDF tolerance. Kept this independent
of production FEA/phase equations. Reference predicts recovery and a late dome.

To avoid fine meshes and hour-scale runs, tested maximum coupled steps 0.5/2/5 s
through 300 s. The 5 s maximum gives 0.0092 nm RMS/0.0174 nm maximum contour change
relative to 0.5 s. A 1000 s 2 s run differs from the time-interpolated 5 s trajectory
by 0.0293 nm RMS/0.0546 nm maximum. The latter is slightly above the 300 s provisional
gate and includes output interpolation error; do not claim full time convergence.
Global defaults remain unchanged; 5 s is explicit in the free-pad long-run preset.

Completed 7000 s in 652.8 s on the existing corrected mesh, with no rejections and
mass drift below 1.9e-14. Center minimum near 500 s, thermal-height recovery near
1000 s, central maximum region near 3200 s. Final center rises 18.708 nm from
thermal initialization, 21.249 nm from original recessed geometry. Whole-profile
agreement with nonlinear reference is 0.171 nm RMS. No input was fitted to force
the central maximum. This supports the transient wall/capillary explanation.

Both models share uncertain interface/kinetic parameters; this is an isothermal
free surface without opposing-pad contact, not experimentally validated bonding.
Next major capability is contact with specified opposing geometry/loading, not
more retuning of the early center shape. Updated playback uses saved phase
contours by default and retains a labeled legacy graph fallback.

## 2026-11-18 — late center lowering reproduced independently

Matched neutral-wall 300 s control reduces center lowering from 0.838 to 0.0275 nm.
Implemented an independent radial Mullins small-slope height solver with the
same diffusivity and wall slope: predicts ~0.866 nm lowering and ridge r~167 nm,
close to the coupled r=165 nm. Analytical radial-mode decay, volume conservation,
and 100/200-cell reference checks pass. Full-profile differences remain 0.233 nm
(negative wall) and 0.099 nm (neutral), so do not claim exact agreement or full
nonlinear/experimental validation. Do not eliminate the inherited wall term to
force a central maximum. See new/RADIAL_DIFFUSION_BENCHMARK.md.

## 2026-11-18 — longer duration reintroduces center lowering

The corrected 300 s baseline passes its numerical acceptance checks but its
center is 0.838 nm below thermal initialization. Do not generalize the earlier
center-pit correction to a guarantee of monotonic bulging. The independent flat
300 s control remains essentially flat (0.000196 nm center change), ruling out
recurrence of the original planar artifact in that test only. Next isolate the
wall-driven component with a neutral-wall 300 s diagnostic; retain the physical
Ta/TaN baseline and avoid a premature 7000 s extrapolation. Analysis and figure:
`runs/duration_review_20261118`.

## 2026-11-17 — corrected-mesh mechanical-driving controls

Completed matched 100 s two-way/frozen/none comparison, reusing the corrected
two-way baseline and running two new controls. Core physics source snapshots
match, initial nodal phase differs by at most 9e-12, configuration and meshes
match, and all accepted time grids match. All histories pass their mode-specific
energy check; a deliberately corrupted history is rejected by the reviewer.
Maximum contour differences from two-way are 0.0494 nm without mechanical force
and 0.0787 nm with fixed initial force. The outer ridge persists in all cases;
its existence is not caused by evolving mechanical feedback. This result does
not remove the importance of initial thermal deformation, which all controls
retain, nor establish that mechanical feedback is negligible at long times.
The corrected application-level spatial uncertainty is not yet quantified.
Prefer a staged duration extension over further calibration at this point.
Report: `runs/corrected_coupling_review_20261117/REVIEW.md`.

## 2026-11-13 — apparent angle is observation-scale dependent

The original 112.5 degree TEM measurement could not be independently located;
the inherited source-code attribution remains provisional. Added saved-contour
angle diagnostics with 10/20/40 nm fitting windows, verified against an analytic
straight interface. Corrected 100 s angles are 109.00/107.03/103.08 degrees.
Do not infer a wall-energy error or recalibrate from one transient finite-window
angle. Obtain a matched-scale experimental profile before a physical validation
claim. No solver coefficients changed; see new/WALL_ENERGY_AUDIT.md.

## User confirmation — Ta/TaN liner present

The user confirmed Ta/TaN between Cu and SiO2. Retain -0.651 J/m² as the inherited
Cu/Ta–TaN wall-energy baseline; do not replace it with neutral wetting to force a
central maximum. Liner identity is established, but the numerical energy and
its apparent-angle provenance still require physical validation. The current
liner representation is an effective phase wall term only: mechanics contains
Cu and SiO2, with no separate liner domain or liner diffusion pathway. Future
run metadata now makes this approximation explicit. Earlier unresolved-identity
notes below record the audit before the user's confirmation.

## Wall energy audit — preserve the hypothesis, expose its provenance

The production wall sign passes a manufactured Young-angle boundary check.
On the corrected mesh, neutral wall preference removes the large outer ridge;
positive preference raises the edge. The inherited -0.651 J/m² value represents
112.516° and is identified in legacy source as Cu/Ta–TaN, not verified bare
Cu/SiO2 data. Asked the user which interface is intended. Preserve the default
pending that information; add provenance and equivalent-angle metadata rather
than retuning to force a central maximum. See [wall audit](new/WALL_ENERGY_AUDIT.md).

## Center-pit correction — numerical defect isolated

A flat interface with zero mechanical forcing and neutral wall energy develops
a 0.501 nm center pit on the original oriented triangles at 10 s. Thus the
dominant pit cannot be interpreted as a physical diffusion prediction. Crossed
triangles reduce the flat-control center change to 0.00020 nm; a Q1 quadrilateral
control preserves radial invariance to roundoff. Preserve the existing P1
conservative maps by using crossed triangles for new coupled runs, with explicit
historical reproduction available. No physical parameter retuning or center
constraint. The corrected 100 s coupled run has center rise +0.120 nm after
thermal initialization, no rejected steps, and mass drift below 1e-14. Its
outer ridge persists and is not physically validated. See
[full evidence and limits](new/CENTER_TRANSPORT_AUDIT.md).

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


## Physical normalization audit — quantitative coupling gate reopened

Analytical integration and independent quadrature agree: the current phase
functional and physical scale give gamma/2 planar surface energy. Treat this as
a blocking issue for quantitative physical interpretation of capillarity versus
FEA, not a reason to discard conservation tests or silently retune parameters.
Next: reconcile energy/kinetic normalization and benchmark before further sweeps.
No solver coefficients were changed in this audit.


## Normalization correction implemented and verified

- Correct physical conversion is 2*gamma/epsilon; normalized phase functional is
  unchanged. Mechanical force uses its derivative divided by this new scale.
- Do not double the phase kinetic coefficient. Integrating the existing mobility
  and Gibbs–Thomson relation already yields B=factor*Ds*delta*gamma*Omega/kBT.
- Default coupled CLI is physical_v1. Historical manifests and low-level tests
  explicitly retain legacy behavior. Static sampled-W coupling is not silently
  reinterpreted as the corrected variational model.
- The corrected 100 s profile retains the near-edge ridge. Reject the hypothesis
  that this factor-of-two issue alone explains that feature; investigate duration
  and boundary-driven morphology before declaring a long-time central bulge.

## Surface observable audit of the reported center recession

The recess-screen 3.5 nm case reproduces the screenshot at 7.107918910 s:
mechanics reference graph center 996.204 nm, but phi=0.5 contour center
998.574 nm (global coordinates), versus nominal 996.5 nm and thermally
initialized contour 999.042 nm. Thus thermal bulging is present, while subsequent
center recession of 0.468 nm and an off-axis maximum at r=216.25 nm remain actual
model predictions requiring investigation. Do not interpret the mass-equivalent
reference graph as total displacement, or force a central maximum by tuning.
The old coarse-mesh two-peak profile remains unsuitable as physical evidence.
Added a saved-data comparison utility and moved the viewer's reference-geometry
warning above its plots. No physics or calibrated parameters changed.
Next: controlled wall-energy and mechanical-force comparisons using actual phase
contours, before attributing the off-axis peak to insufficient anneal duration.
