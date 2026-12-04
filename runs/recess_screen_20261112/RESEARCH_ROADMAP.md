# Research development status and roadmap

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
