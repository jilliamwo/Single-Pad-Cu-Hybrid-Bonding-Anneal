## 2026-11-24 — Full-anneal OFAT study

User priority is temperature, dielectric, initial shape and recess sweeps before opposing-pad contact. The agreed design has 12 cases: baseline + 2 temperatures + 5 dielectrics + 2 shapes + 2 recesses. Shapes are parabolic ±3.5 nm center-to-rim, fixed rim, with different initial Cu volumes. Native initial and evolving mechanics now select the same dielectric; shaped cases load their own reference occupancy before thermal initialization. Short integration checks precede full holds. See [FULL_ANNEAL_SWEEP.md](FULL_ANNEAL_SWEEP.md) for assumptions, run/resume and analysis commands. Full-sweep completion must be established from run status, not inferred from these implementation notes.

# Research development status and roadmap

## Current milestone — 2026-11-23

- Functional coupled free-pad anneal now demonstrated through 7000 s; center
  depression is transient and a central dome forms around 3200 s in this scenario.
- Independent nonlinear-curvature reference implemented and verified; full
  profile agreement is 0.171 nm RMS at 7000 s, using the same uncertain inputs.
- Production mesh unchanged; explicit 5 s maximum step enables 10.9 minute
  runtime. Temporal sensitivity checked at 300 s and approximately at 1000 s,
  not proven converged over the entire 7000 s hold.
- Updated playback shows phase contours, not the mass-equivalent reference
  graph as the primary surface. Archives and plots are available locally.
- Next physical milestone: opposing-pad/contact treatment and eventual void
  closure. The completed run is not a bonded-pair simulation. Geometry/loading
  must be specified before adding that change to the governing model.
- Physical validation of wall energy/diffusivity, thermal reference, creep and
  local plastic-history approximation remain important uncertainties; numerical
  success and reference agreement do not remove them.

This current milestone supersedes the historical tasks below.

Latest 2026-11-18: the matched neutral-wall 300 s comparison and an independent
radial sharp-interface small-slope benchmark are complete. Wall preference drives
the large late center lowering, reproduced by the independent formulation.
The prior request for a neutral-wall control is satisfied. Next assess nonlinear
slope effects or compare a matched experimental profile; preserve the baseline
instead of retuning to impose a center maximum. See new/RADIAL_DIFFUSION_BENCHMARK.md.

2026-11-18 priority: the 300 s duration extension is complete. Center lowering
returns after the initial rise, despite passing mass/energy checks; the flat
control remains stable through 300 s. Resolve its mechanism with a matched
neutral-wall 300 s control before longer production anneals. This supersedes the
earlier instruction to start the duration extension. No parameter retuning.

2026-11-17 update: corrected-mesh 100 s controls now quantify the small early
surface effect of evolving mechanical driving (maximum contour differences
0.049–0.079 nm across controls). The phase/wall-driven ridge survives all modes.
Mass, matching-state, accepted-time-grid and driving-energy checks pass.
Next milestone: staged duration extension starting at 300 s on the existing
crossed mesh, with profile, angle and conservation diagnostics. Keep physical
validation of the inherited Ta/TaN energy separate; no new fine mesh or automatic
7000 s production run. See `runs/corrected_coupling_review_20261117`.

Current priority after the center-pit audit: crossed-triangle phase discretization
passes the flat-interface gate; coupled 10 s and 100 s runs preserve the initial
central thermal bulge. Conservative transfer passes on the new mesh. The remaining
outer groove/ridge requires wall-energy/contact-angle verification and physical
validation. Do not attribute the old center dip to plasticity or short duration.
Wall controls now confirm that the inherited negative wall preference drives the
large ridge. Its sign passes the Young-angle verification, and the user confirmed
the Ta/TaN liner. Preserve the inherited input; next assess its apparent-angle
provenance and sensitivity rather than change wall preference to force a central
maximum. Liner mechanics is not separately represented. See [wall audit](new/WALL_ENERGY_AUDIT.md).
See [audit and results](new/CENTER_TRANSPORT_AUDIT.md). The assessment below records
the earlier development starting point and is not the current feature inventory.

Assessment: 2026-11-12. Authoritative current plan; MODEL_STATUS.md also retains
historical development entries. Inspected current solvers, coupled drivers,
calibration utilities, verification reports and saved 100 s results. Recent git
commits include d4900c6 and 47649d0; substantial working development is uncommitted.

| Component | Current status | Blocking issues | Next milestone |
|---|---|---|---|
| Phase-field solver | Axisymmetric CH; Arrhenius Cu mobility, degenerate mobility, wall energy, mass and energy diagnostics, saved fields | None for scoped exploration; old 20x44 mesh unsuitable for quantitative surface claims | Reusable surface-focused baseline and quantitative morphology outputs |
| Python FEA solver | Axisymmetric elasticity/J2 plasticity, thermal mismatch, displacement/stress/energy fields; analytical and boundary checks | None for fixed Cu/SiO2 geometry | Reuse in controlled coupled studies and export fields |
| Material models | Constant E, nu, alpha; Cu bilinear hardening; alternative material factories and calibration records | No general temperature-dependent constitutive data; blocks claiming such support, not fixed-property sweeps | Explicit frozen-property assumption; later tabulated alpha(T), E(T) |
| Field transfer | One-way interpolation; conservative column mass and occupancy maps; transpose energy derivative | None within existing serial graph geometry | Reuse tested maps; preserve coordinate/quantity labels |
| Multiphysics coupling | Static one-way and staggered variational two-way both operational | No integration blocker; local spatial plastic history is an unvalidated transport assumption | Controlled, reproducible parameter studies without further coupling complexity |
| Validation | Analytical mechanics, mass balance, energy derivatives, retry recovery and case comparisons | Quantitative physical predictions not established; mesh dependence exceeds earlier coarse-grid feedback signal | Treat numerical gates separately from calibration and physical validation |
| Parametric studies | Mechanics-only calibration sweeps exist; coupled driver hard-codes temperature and exposes few physical controls | Hard-coded coupled temperature prevents consistent temperature studies | Coupled study manifest, parameter propagation, summary datasets and figures |

## Selected task

Milestone 4, first slice: automated coupled sweeps of hold temperature, diffusivity
factor and wall energy, with the existing geometry/material constants. Reuse the
existing engine, phase solver, transfer, visualization and failure handling.
Do not reopen ANSYS calibration or build another coupling formulation.

## Milestone gates

1. Functional FEA: provisionally complete for the scoped geometry/constitutive
   laws. Reuse analytical expansion, thermal scaling and boundary verification.
2. Phase baseline: working; surface-focused mesh is the exploration baseline.
   Require mass drift <1e-10 and successful completion; shape convergence and
   physical kinetics remain separate, nonblocking research uncertainties.
3. Coupled prototype: complete with limitations. Reuse incremental-energy
   derivative (~4e-7 relative error), admissible J2 states and transactional retry
   tests. One-way remains available; two-way is an experimental option, not a
   proven necessity.
4. Research workflow: implement restricted parameter sweeps now. Gate: same input
   reaches FEA and phase; defaults reproduce saved results; failures are explicit;
   structured outputs separate initial thermo-mechanics from mass redistribution.
5. Expanded physics: defer contact/bond closure, transient heat flow, creep,
   multiple pads and new-metal kinetics until a research question requires them.

## Issue classification

- Blocking: any inconsistent parameter propagation, failed solve, mass/energy
  violation, or mislabeled coordinate/physical contribution. Fix immediately.
- Important nonblocking: 22 C reference unverified; constant material properties;
  local spatial history; smoothing length; incomplete spatial convergence;
  unvalidated diffusion/wall parameters. Document in every study interpretation.
- Future refinement: minor ANSYS corner discrepancies, speed optimization and
  additional calibration without a specific research hypothesis.

## Reuse and limits

Use run_model.py run for the preserved one-way path; run_model.py coupled for
staggered tests; run_variational_demo.py for the shared numerical core. Reuse
new/validate_baseline.py, validate_driving_controls.py, validation reports under
new/verification_results, and the saved surface30/surface40 runs. Do not launch
fine uniform meshes or restart calibration. Mechanics geometry remains 250 nm
Cu radius, 500 nm dielectric radius, 500 nm base and nominal pad heights, 3.5 nm
recess. General geometry/metal sweeps require more than exposing CLI arguments.


## Cycle outcome

Implemented run_study.py and studies/temperature_screen.json. Temperature,
diffusivity factor and wall energy now reach the shared coupled core; initial
thermal displacement, phase contours and reference-graph changes are exported
separately. Initial/final displacement, stress and energy fields are available
in XDMF. The 200/250/300 C five-second study completed on the surface-focused
mesh (27 accepted updates and zero rejections per case).

Numerical gates passed: default saved-solution regression, zero-mobility/no-phase
motion despite thermal deformation, parameter routing, finite contour exports,
mass conservation (maximum 1.15e-14), incremental energy/dissipation checks and
increasing existing Arrhenius rate with temperature. These are workflow and
numerical verification, not physical validation. No calibration was restarted.

Next single task: use the study runner to separate mobility and wall-energy
sensitivity at fixed temperature on the improved mesh. Keep geometry/material
and contact extensions behind their own explicit integration gates.


## Mobility/wall cycle outcome

Completed five matched 10 s cases at 250 C and a sixth rate-rescaling control.
Each sensitivity case has 37 accepted steps, zero rejections and mass drift
below 9e-15. Maximum contour rise is 0.707/0.883/1.123 nm for mobility factors
0.05/0.1/0.2. At fixed factor 0.1, wall energies -0.3/-0.651/-1.0 J/m² produce
0.283/0.883/1.498 nm rises. Brackets are sensitivity hypotheses, not measured
confidence intervals, fitted values or recommendations for a material interface.

Halving mobility while doubling the duration and complete time grid reproduces
the baseline phase field to 1e-15 and contour change to 6e-14 nm. This numerical
identity supports interpreting mobility as the clock multiplier for this fixed-T,
rate-independent formulation; wall energy changes the driving potential. It
would not generally apply to ramps, creep or other independently timed physics.

Next single highest-value implementation: parameterize initial recess depth
consistently across native geometry, phase initialization, transfer and exports.
This extends Milestone 4 to a geometric variable without rebuilding the solvers.
Physical calibration and full convergence remain separate research gates.


## Recess parameterization delivered

The first geometric sweep is implemented without rewriting either solver.
Native material geometry, phase initialization and energy-transfer cutoffs use
the requested recess. Three 10 s cases (1/3.5/7 nm) complete; analytical Cu
volumes, mass/energy gates, native sampling support and zero-recess execution
pass. The 3.5 nm regression differs from the previous phase field by 1.03e-11.

Maximum phase-contour rise is 0.902/0.883/0.849 nm. Relative to the initial
thermally displaced dielectric edge, final maximum contour heights are
+0.260/-2.235/-5.774 nm. These are frozen-reference geometric diagnostics,
not contact/bonding predictions. Defaults and material constants are unchanged.

Next highest-value task: parameterize Cu pad radius across mechanics, phase
domain, radial transfer, sampling and plotting with a fixed outer dielectric
radius. This advances feature-size studies; do not treat radius as a label-only
parameter or assume recess support implies arbitrary geometry support.


## Physical-audit priority override

A planar-interface audit found that phase_potential integrates to eps/2, while
the coupled driver's physical scale uses gamma/eps. Thus the current reported
1.7 J/m² input corresponds to 0.85 J/m² planar interfacial energy in the coupled
functional; the wall coefficient is also halved. Their ratio can remain intact,
but their balance against physical FEA energy is not correctly identified by
the current documentation. See phase_energy_normalization_audit.json.

This supersedes radius sweeps as the next task. Resolve the energy, mechanical
chemical-potential and kinetic normalization consistently, with a planar-interface
and surface-relaxation benchmark, before more quantitative parameter claims.
No equations or saved results were changed during this diagnostic audit. Existing
conservation/regression results remain numerical checks of the implemented model,
not proof that its parameters have the intended physical normalization.

The current outer-radius ridge is phase contour redistribution, not the FEA
vertical-displacement profile. At the 250 C baseline, initial mechanical uz is
2.547 nm at the center and 1.520 nm at the edge. After 10 s, the phase contour
has a ridge near r=209–216 nm and a depressed outer edge. Short time may localize
wall-driven evolution, but does not guarantee a center-peaked 7000 s result.


## Physical normalization gate resolved

Implemented explicit physical_v1 and legacy_half_energy versions. Corrected
conversion doubles physical phase/wall energy and halves the initial mechanical
chemical-potential field. Existing phase kinetic coefficient is unchanged: its
integrated sharp-interface coefficient already equals the intended B. Legacy
study manifests are pinned; no archived result is overwritten.

Independent gates pass: planar gamma=1.7 J/m² and wall jump; kinetic coefficient
at three temperatures and widths; unchanged pure-phase trajectory; legacy
regression; half initial mechanical force. Production phase residual relaxes a
small sinusoidal interface within 4.59% of analytical B*k^4 (10% finite-width
numerical gate), conserving mass. This is not experimental validation of Ds.

Corrected 10 s and 100 s runs complete. The 100 s run takes 83.6 seconds, 217
updates, zero rejections, and differs from legacy contour evolution by 0.0182 nm
RMS / 0.0356 nm maximum. The edge ridge persists. Results:
runs/normalization_100s_review_20261112 and runs/physical_100s_20261112.

Next highest-value task: a staged corrected-duration trajectory beyond 100 s,
with explicit separation of FEA displacement, absolute phase contour and contour
change. Check time-step sensitivity at selected milestones; do not infer contact
or force a central peak. Do not resume parameter sweeps merely to match a desired
shape. Physical transport, material data and contact remain separate limitations.
