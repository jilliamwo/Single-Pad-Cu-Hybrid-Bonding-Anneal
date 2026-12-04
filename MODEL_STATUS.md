## 2026-12-04 — SiO2 / Polyimide A initial-shape contours

User selected Polyimide A. Added mirrored Cu phi=0.5 contour plots and an offline six-panel comparison at `share/cu_profile_contours.html`; original SiO2 dished/flat/protruded and Polyimide A flat cases reused. Two new Polyimide A ±3.5 nm center-offset cases passed 1 s initialization, energy and mass checks (max drift 1.75e-14); full 7000 s runs launched at `runs/polyimide_shapes_20261204`. Same 250 C, 3.5 nm rim recess and production meshes. Shapes defined before heating; fixed-rim shape changes volume. These added cases examine material/shape interaction, not the original OFAT design alone. Pending panels are labeled, never filled with surrogate results. Background worker will rebuild contours, append two PowerPoint slides, and refresh the all-in-one HTML after completion. Images supplied by user are qualitative shape references, not measured geometry or evidence of modeled curing/array erosion.

## 2026-11-25 — All 14 full anneals completed

2026-11-25: t350 reached 7000 s and saved completed status, fields and archive, then MPI_Finalize failed with an OFI en0 I/O error. Independently rechecked saved duration, finite contours, energy/dissipation, mass and initialization. All passed. run_study --resume recovered the study summary without rerunning simulations; original shutdown error retained in t350.log. Combined comparison plots regenerated.

## 2026-11-24 — OFAT extension

Added and short-tested 350 °C/SiO2 and 250 °C/Diamond, both flat 3.5 nm recess. Full 7000 s extension launched at `runs/full_anneal_extension_20261124`; not yet completed. Diamond provisional isotropic E1050 GPa, nu0.1, constant 300 K CTE1.07e-6/K, sourced from Element Six 2024 handbook; see FULL_ANNEAL_SWEEP.md. After completion the worker builds `runs/full_anneal_combined_20261124` with linked cases and updated 14-case comparison figures. Original runs are preserved.

Full study launched in `runs/full_anneal_ofat_20261124` (12 × 7000 s); inspect its status for completion. All 12 one-second integration cases passed, maximum relative mass drift 2.38e-14, saved energy/dissipation gates passed, and initial Cu volumes matched exact reference-graph integration. Resume behavior and four comparison plot generators were exercised. These are numerical checks, not full-study results or experimental validation.

## 2026-11-24 — Full-anneal OFAT study

User priority is temperature, dielectric, initial shape and recess sweeps before opposing-pad contact. The agreed design has 12 cases: baseline + 2 temperatures + 5 dielectrics + 2 shapes + 2 recesses. Shapes are parabolic ±3.5 nm center-to-rim, fixed rim, with different initial Cu volumes. Native initial and evolving mechanics now select the same dielectric; shaped cases load their own reference occupancy before thermal initialization. Short integration checks precede full holds. See [FULL_ANNEAL_SWEEP.md](FULL_ANNEAL_SWEEP.md) for assumptions, run/resume and analysis commands. Full-sweep completion must be established from run status, not inferred from these implementation notes.

# Model status and next work

## Latest milestone — 2026-11-23

Completed a 7000 s isothermal **free-pad** two-way FEA/phase simulation on the
existing 30x66 crossed mesh. Runtime 652.8 s (10.9 minutes), 1423 accepted steps,
zero rejected steps, maximum relative mass drift 1.86e-14; saved energy plus
plastic-dissipation acceptance checks pass. No creep, opposing pad or contact.

The center dips by about 1.36 nm around 500 s, recovers the thermal initial height
around 1000 s, and becomes the highest region (within the central 5 nm) around
3200 s. At 7000 s the maximum is at the axis: +18.708 nm from thermal initialization,
+21.249 nm from the original recessed top, global z=1017.749 nm. Event times are
sampled at roughly 100 s cadence, not precise physical transition times.

Implemented and verified an independent nonlinear axisymmetric capillary graph
solver. It predicts the same dip/recovery/dome sequence; full-profile RMS
disagreement at 7000 s is 0.171 nm. This is formulation/numerical corroboration,
not independent material or experimental validation: both share diffusivity
and wall-energy assumptions. Spatial convergence of the full coupled application,
full-duration temporal convergence, history transport and physical parameter
validation remain unresolved. Time-step checks pass the provisional 300 s gate;
the 1000 s comparison is about 0.055 nm maximum including output interpolation.

View `runs/full_anneal_review_20261123/anneal_evolution.png` and
`runs/coupled_7000s_dt5_20261123/evolution.html`. Playback now defaults to actual
saved phase contours with explicitly labeled thermal/original references.
Next high-value physical capability: opposing-pad/contact constraints, with
geometry/loading specified before interpreting this free-pad trajectory as
bond closure. Preserve the inherited Ta/TaN assumption; no retuning to force a dome.

Older updates below record development history and superseded next steps.

Latest: neutral-wall 300 s results isolate the dominant late center depression
to wall preference (-0.0275 nm neutral versus -0.8375 nm Ta/TaN baseline).
An independent radial small-slope surface-diffusion solver reproduces the
baseline depression (~-0.866 nm) and ridge location (~167 nm), with analytical
mode, mass and radial-resolution checks passing. This supports the mechanism
under the assumed boundary condition, not experimental accuracy. See
[independent benchmark](new/RADIAL_DIFFUSION_BENCHMARK.md). No physical parameters
or production mesh changed. Next: nonlinear-slope or experimental-profile check.

2026-11-18: the user's corrected 300 s run is complete and analyzed. Mass/energy
checks pass, no steps rejected, runtime 198 s. The center falls to -0.838 nm
relative to thermal initialization (still +1.704 nm above the original top).
The ridge moves from r=183.75 nm at 100 s to 165 nm at 300 s. A flat-interface
300 s control retains only 0.000196 nm center change, so the old planar pit has
not returned; curved-interface spatial/physical accuracy remains unestablished.
Next: matched 300 s neutral-wall diagnostic, not a 7000 s production run.
See `runs/duration_review_20261118/REVIEW.md`.

2026-11-17: matched 100 s mechanical-driving controls on the corrected mesh are
complete. Relative to evolving two-way feedback, no mechanical phase force gives
0.0227 nm contour RMS difference (0.0494 nm maximum); fixed initial force gives
0.0334 nm RMS (0.0787 nm maximum). All retain the same initial thermal bulge and
the outer ridge. All use 217 accepted steps, no rejections, mass drift below
1.6e-14 and pass their appropriate driving-energy checks. These are model
sensitivities, not spatially converged physical differences. See
`runs/corrected_coupling_review_20261117/REVIEW.md`. Next: a staged 300 s corrected
baseline to assess duration dependence, retaining the inherited Ta/TaN wall
assumption explicitly; do not resume calibration solely to force a central peak.

Latest milestone: the center pit was reproduced as a phase discretization error,
including on a flat, neutral-wall, mechanics-free interface. Crossed triangles
on the same 30x66 grid reduce its 10 s center artifact from 0.501 nm to 0.00020 nm.
The corrected coupled model gives center changes -0.00014 nm at 10 s and +0.120 nm
at 100 s, with mass/energy checks passing; the 100 s run takes 88 seconds.
New coupled CLI defaults use this mesh; old study manifests explicitly retain
their historical triangulation. See [CENTER_TRANSPORT_AUDIT](new/CENTER_TRANSPORT_AUDIT.md).
Next: assess the wall-driven groove/ridge and boundary-energy interpretation
before longer anneals. A maximum at the pad center is not imposed or guaranteed.
Follow-up controls now isolate the large ridge to the inherited negative wall
energy. Its Young-angle sign passes verification, but the legacy parameter is
identified with Cu/Ta–TaN. The user confirmed the Ta/TaN liner; retain the baseline
without treating the numerical wall energy as independently validated. The liner
enters the phase wall energy only, not a separate mechanics domain. No physical
parameter changed. See [wall audit](new/WALL_ENERGY_AUDIT.md).

Previous milestone: the physical phase/FEA normalization is corrected and versioned.
physical_v1 gives the intended 1.7 J/m² planar energy while preserving the proper
pure-surface diffusion clock. Analytical and numerical relaxation gates pass
(4.59% rate error). A corrected 100 s run completes in 84 seconds, with conserved
mass and energy/dissipation acceptance; its contour differs from legacy by
0.0182 nm RMS. The edge ridge persists. See new/PHYSICAL_NORMALIZATION.md and
runs/normalization_100s_review_20261112. Next: staged longer-time assessment,
not new calibration or radius sweeps before understanding the evolving profile.

The older sections below retain development history, including superseded
"next" items. They do not supersede the milestone-driven roadmap.

## Completed

- Native axisymmetric thermoelastoplastic mechanics: Cu J2 plasticity, elastic
  SiO2, stated geometry and constraints. Mechanical outputs calibrated against
  available ANSYS exports; this is not universal validation for all materials.
- Static one-way mechanics → phase-field coupling, with the archived phase-field
  equations preserved and equation/transfer tests passing.
- Paired 100 s native/ANSYS-input runs: final surface RMS difference 0.0520 nm
  on the routine mesh. Both paths shared that mesh's discretization error.
- Time sensitivity: approximately first-order on the coarse mesh; halving dt
  from 0.5 to 0.25 s changes the fine-mesh surface by 0.00109 nm RMS.
- Spatial sensitivity: at matched dt=0.25 s, surface RMS differences shrink from
  0.06544 to 0.01641 nm over three meshes, consistent with approximately second
  order for this output. This is not convergence of every mechanical field.
- Saved-field energy audit: mismatch is strongly concentrated near the Cu outer
  corner. Changing the ANSYS source mask does not explain the sampled discrepancy.

## Current stage

The implementation is working and has useful numerical verification. We are
assessing quantitative accuracy of the coupled model, not declaring the complete
ANSYS transient workflow replaced or the bonding physics fully validated.

## Open

- Separate corner mechanical-field differences from nodal/cellwise energy
  representation and interpolation differences.
- Verify the ANSYS stress-free reference temperature; 22 C remains an assumption.
- Confirm quantitative phase kinetics and wall parameters against physical data.
- Longer-duration behavior and generalization to other materials/temperatures.
- Two-way mechanical feedback, transient heat conduction, contact and creep are
  not implemented in the active static coupling.

## Runtime and workflow constraints

The user runs production simulations; the assistant analyzes and develops code.
Do not request or launch another 400 × 880 or finer uniform phase mesh: the user
reported multiple-hour runtime and explicitly ruled out repeating such fine
meshes. Reuse the benchmark. Use 100 × 220 for routine screening and reserve
200 × 440 for selected checks, considering runtime. Prefer saved-field analysis
and short tests; do not automatically escalate refinement or duration.

## Next

Continue corner-field and transfer diagnostics using saved data. No new user
simulation is required now. Preserve current physics until a specific discrepancy
is isolated. A later short energy-off experiment, if needed, can test whether the
remaining energy mismatch materially changes evolution without a fine-mesh run.

Saved corner sampling now confirms that the mismatch persists across all three
existing grids, with approximately 99% of upper-layer squared mismatch near the
outer edge. No extra fine simulation was performed. A routine-mesh energy-off
configuration and `compare --study energy` are ready to assess whether the whole
energy term materially affects the 100 s trajectory while retaining initial shape.


## Energy ablation result (2026-10-20)

The completed routine-mesh 100 s ablation preserved the initial mechanical shape
and set energy forcing exactly to zero. On/off final surface difference is
0.01595 nm RMS, 0.05989 nm at the edge, and 0.00089 nm at the center. The edge
effect is about 0.83% of total energy-off descent. This supports treating frozen
energy forcing as a modest short-time correction in this case, while retaining
the term. It does not validate the energy field or bound long-time effects.
No additional fine-mesh run is needed. Prioritize reference-temperature provenance
and physical validation of shared phase-field kinetics/wall inputs over tuning
corner energy to improve this short-time surface agreement.


## Two-way coupling development

The first prerequisite is implemented: fixed-mesh mechanical solves can continue
from copied plastic history and dimensionless displacement. Small-mesh tests pass
for split heating/cooling, same-load re-equilibration, and failed-call rollback.
The active phase runner still uses static one-way coupling. Evolving-geometry
history transport, coordinate consistency and transactional feedback remain to be
implemented; see `new/TWO_WAY_COUPLING.md`. No production or fine-mesh run was used.


The phase/reference mapping prerequisite is now implemented and verified on small
meshes. It follows the existing vertical-only initial-shape convention, preserves
subsequent phase changes, and rejects unsupported domain crossings. It is not a
conservative material transport map. The active simulation still uses one-way
coupling: diffuse occupancy versus sharp mechanical initialization and plastic
history treatment in newly occupied/vacated Cu remain the next implementation work.

Experimental mechanics feedback now has a working propose/commit API: a changed
binary Cu occupancy can trigger a mechanical solve with retained plastic history,
and failed/discarded trials leave accepted mechanics untouched. New Cu is rejected
by default; an explicit virgin-at-reference assumption exists only for experiments.
Small-mesh erosion/growth and rollback tests pass. The phase loop is still not
connected. Binary cell-centroid occupancy is nonconservative and can miss subcell
surface movement; reference-volume diagnostics expose this limitation. Do not
present this prototype as a validated two-way phase-field simulation.

## Experimental phase-loop connection

An optional programmatic feedback adapter now connects phase evolution, trial
mechanics, and updated energy. Small end-to-end rollback tests pass; a separate
synthetic growth test confirms energy is transferred in newly occupied Cu.
The tiny evolving-phase test itself changes no binary cells, so it is a control-
flow test, not physical validation. Production `run_model.py` remains one-way.
The unresolved binary/nonconservative transfer and new-Cu history assumptions
must be addressed before asking for meaningful long feedback simulations.
No user simulation is needed at this point, and no fine-mesh run is proposed.

## Conservative geometry transfer (2026-10-27)

An axisymmetric clipped-cell volume-fraction map is implemented and tested. It
preserves the supplied reference graph to roundoff and detects subcell motion
without mesh refinement. Experimental trials now carry the fraction map and
record binary-versus-graph volume error, but their constitutive solves still use
binary occupancy. Fractional plasticity/history rules remain to be implemented.
The saved-run audit also finds ~0.00927% reconstructed-graph volume drift despite
conserved diffuse phase mass; this is reported separately rather than corrected
by an artificial height shift. No new user simulation is needed yet.


### Fractional-cell mechanics update

The experimental two-way Python API now supports `occupancy_mode="fractional"`.
Small surface changes affect equilibrium without binary cell jumps. Cu uses its
intrinsic plasticity law; fraction weights stress and elastic energy once.
Partial-cell history uses an explicit homogeneous virgin-Cu mixing approximation;
growth is still rejected unless that policy is selected. Small mechanics and
four-step coupled rollback/retry checks pass. Production CLI remains static.
See `new/TWO_WAY_COUPLING.md` for equations, limitations, and verification commands.
Next: reconcile conserved diffuse phase mass with the mechanics surface-volume
map. No user production simulation or finer mesh is needed yet.

### Conservative phase-mass change transfer

Implemented opt-in `MechanicalFeedback(..., transfer_mode="column_mass")` for
fractional mechanics. Radial weighted projection converts changes in diffuse
phase mass to a mass-equivalent height graph, anchored to initial sharp geometry.
Exact integration and a pre-commit mechanics/phase balance check preserve mass
changes without a global surface offset. Analytic, independent FE integration,
and four-step coupled rollback/retry tests pass; maximum mechanics-volume drift
in that small test is 3.4e-16. Existing binary feedback and static weak-form
regressions pass.

The mass-equivalent surface is not the phi=0.5 contour: their difference reaches
0.882 nm on the tiny workflow mesh. Next is practical-mesh comparison and
transfer/update-interval sensitivity, not a new fine-mesh production run.
Constitutive/history mixture assumptions remain experimental. Production CLI
remains static and no user run is needed yet.

### Routine-mesh saved-field mass-transfer audit

Reused `runs/native_dt05_100s/phi.h5` on the existing 100x220 phase mesh; no new
simulation. Mass-equivalent versus contour height-change difference is 0.06356 nm
RMS and 0.18848 nm maximum, largest near the edge. At 101, 201, and 401 radial
projection nodes the profiles agree within 7e-10 nm. Keep existing 201-node
sampling; extra projection refinement is unnecessary for this saved field.
Mass changes agree with independent P1 integration to roundoff, and all reference
heights remain inside the mechanical domain. See `runs/column_mass_audit/ANALYSIS.md`
and its comparison plot. This verifies transfer resolution, not physical accuracy
or two-way evolution. Only endpoint fields exist: next is a short controlled
routine-mesh feedback/update-interval pilot, not a long or fine-mesh simulation.

### User-run two-way pilot ready

Added `run_feedback_pilot.py`: a separate experimental runner comparing mechanics
updates every 0.25 versus 0.5 s during two independent 2 s cases. Both use phase
100x220, mechanics80x80 per layer, identical initial native mechanics, fractional
occupancy, conservative column-mass transfer, and explicit virgin-Cu history
mixing. Phase dt is fixed at0.25 s to isolate interval sensitivity. Failure stops
and packages diagnostics rather than changing timestep. No production defaults
changed. The paired smoke test and archive-content checks passed; overwrite
protection was exercised. Routine pilot has not been run by the assistant.
Next action: user runs the command in RUNNING_THE_MODEL.md and provides the one
analysis.zip for interval-sensitivity review before any longer simulation.

### Routine two-way pilot analyzed (2 s)

`runs/feedback_pilot_20261028_170827` completed both cases without rejection.
Initial surfaces and energy arrays match exactly. Mechanics updates every 0.25 s
versus0.5 s yield surface differences 2.636e-5 nm RMS and 1.901e-4 nm maximum;
sampled energy relative L2 difference is 0.004845%. Phase mass and mechanics volume
remain conserved to roundoff; final intrinsic yield residual is below 5.1e-7 Pa.
Total runtime 82.76 s on the existing 100x220 phase/80x80 mechanics setup.
Mass-equivalent versus contour geometry discrepancy reaches 0.24056 nm, larger
than update-interval differences. This remains an experimental representation
assumption. Review saved in the run's ANALYSIS.md and repackaged archive.
Next user run: same paired study extended to 10 s using `--duration-s 10`. No mesh refinement or long run requested.

### Ten-second interval pilot reviewed; feedback-effect study ready

`runs/feedback_10s_20261028_175051` completed 40 steps per case without rejection.
Surface interval differences: 1.497e-5 nm RMS, 9.031e-5 nm maximum; energy relative
L2 difference 0.003606%. Mass is conserved to roundoff; final yield residuals
below 5.4e-7 Pa. Total runtime 213 s; 0.5 s mechanics updates save about 34% of
case runtime versus 0.25 s. Use 0.5 s provisionally for the next short check.

Added `--study feedback_strength`: updated versus frozen energy with identical
initial mapped energy, initial geometry, meshes, and phase timesteps. Both the
new smoke comparison and existing interval smoke regression pass. Next user run
is the 10 s feedback-effect command in RUNNING_THE_MODEL.md; it isolates whether
feedback materially changes surface evolution. No mesh refinement requested.

### Ten-second feedback effect measured

Analyzed `runs/feedback_effect_10s_20261029_194735`. Same initial mapped energy
and geometry confirmed. Updated versus frozen surface difference: 0.001763 nm
RMS, 0.010560 nm maximum at the edge, approximately 0.27% of frozen edge movement.
Sampled energy differs by 1.966%; center surface difference is negligible.
Both cases completed without rejection and conserved phase mass to roundoff.
The effect exceeds measured update-interval sensitivity by over 100x, but remains
small and subject to unvalidated surface/history assumptions. The geometry
representation discrepancy reaches 0.24013 nm; it is not a quantified error bound.
Saved review.json, ANALYSIS.md and feedback_review.png in the run directory.
Next user run: same feedback-strength pair for 100 s, same practical mesh, dt0.25 s
and 0.5 s mechanics updates. This tests effect accumulation over the established
100 s horizon, not a new physical feature or fine-mesh study.

### Visualization added

Created a contour-evolution GIF from the saved 10 s feedback run, without rerunning
simulation: runs/feedback_effect_10s_20261029_194735/anneal_surface.gif.
Added reusable new/animate_surface.py for saved contour histories. Added pilot
flags --write-fields and --save-interval-s and time-resolved mechanical_energy
XDMF/HDF5 export alongside phi. Small paired export test passes with snapshots at
0,0.05,0.1 s. ParaView can inspect future field-enabled runs; past pilot contours
cannot reconstruct missing full phase fields. Stress/displacement history export
and a dedicated interactive viewer remain possible follow-up work, not implemented.

### Per-update mechanics diagnostics added

No completed 100 s feedback study was present at the 2026-10-31 workspace check.
Added stored-elastic-energy totals in physical joules and Cu volume in m^3,
including axisymmetric 2*pi*L0^3 scaling. Every accepted feedback record now saves
these quantities, plastic/yield/solver statistics, and the actual mass-equivalent
reference graph. A latest_mechanics_surface.csv also exposes that graph in nm.
Fractional mechanics tests verify energy/volume scaling; the coupled rollback
regression passes. This adds observability without changing governing equations
or the feedback algorithm. It is not a plastic-dissipation or total-energy balance.
The next user run remains the prepared 100 s updated-versus-frozen comparison;
optional field export enables ParaView playback on the existing practical mesh.

### 100 s paired feedback milestone (reviewed 2026-11-01)

`runs/feedback_visual_100s_20261101_202156` completed400 steps/case and200 feedback
updates without rejection, in12.81 minutes. Updated-minus-frozen contour effect:
0.005225 nm RMS,0.023365 nm maximum at the edge; sampled energy difference4.239%.
Phase mass and mechanics volume remain conserved to roundoff. All101 phase and
energy snapshots are present in both cases. Saved review, contour animation,
and exact final phase-bound excursion audits. Excursion content is about5e-9 of
phase mass globally; small local overshoots remain and were not clipped.

This establishes a practical100 s experimental two-way baseline, not physical
validation. Mass-equivalent/contour differences, plastic-history mixing, and
stress-free reference assumptions remain. Full100 s coupled timestep/update
sensitivity is not established by the earlier10 s interval test. Next priority
is those verification/physical assumptions rather than automatically increasing
duration or adding a fine mesh. No new production run requested with this review.

### Controlled coupled timestep study prepared

Added `run_feedback_pilot.py --study time`: compare dt0.25 versus0.125 s while
holding mechanics updates at0.5 s in both cases. Meshes, initial state, and all
other model parameters remain identical. Per-case configurations are saved;
actual update times and initial surface/energy arrays are checked for equality.
Small test passed:4 versus8 phase steps and two identical physical update times.
Next user run is the100 s time study in RUNNING_THE_MODEL.md, to assess temporal
sensitivity of the coupled baseline before extending duration or interpreting
the small feedback signal as quantitatively accurate. No fine mesh requested.

### 100 s coupled timestep study reviewed (2026-11-02)

`runs/feedback_time_100s_20261102_001431` completed dt0.25 and dt0.125 s cases,
with the same200 physical mechanics-update times, no rejected steps, and conserved
mass to roundoff. Final surface differences:0.0005324 nm RMS and0.0010811 nm maximum.
Temporal shift is about10% of the earlier RMS feedback effect and4.6% at the edge,
but122% of the tiny center feedback effect. Do not claim a quantitatively resolved
center feedback signal. A matched fine-dt frozen control was not run, so these
ratios are comparisons, not error bounds. Base case reproduces the prior baseline.

Total runtime55.5 minutes, with substantial case-to-case runtime variation.
No additional timestep or mesh refinement run requested. Keep dt0.25 s/update0.5 s
as the documented exploratory baseline; dt0.125 s is the sensitivity reference.
Next priority: physical geometry/history-transfer assumptions and their sensitivity
at the existing mesh, rather than assuming this test validates those assumptions.

### Geometry/history assumption audit

Reused the saved100 s graph sequence: cumulative reference-graph gains and losses
each equal0.182323% of initial Cu volume, with final changed regions each0.147814%.
This measures geometry redistribution, not unique atoms or history transport.
The existing virgin-Cu rule discards history from removed material and introduces
zero-history material where Cu grows. Volume conservation alone does not justify
that physical assumption. Added accepted-update history budgets separating
transfer removal from subsequent mechanical plastic loading; fractional tests
verify the balance identity and nonnegative loading increment. Old maximum-state
statistics cannot reconstruct this decomposition. No new production run requested.

### Diffusion flux versus plastic-history closure reviewed

Inspected the existing weak form and primary literature. The conserved phase flux
is J=-kinetic_rate*16*phi_old^2*(1-phi_old)^2*grad(mu_new). It does not specify
lattice velocity, recovery, or transport of plastic internal variables. Conserving
weighted plastic history is not a physical law implied by conserved phase mass.
The current virgin-Cu rule remains an explicit approximation; no alternative was
silently enabled. Decision/rationale recorded in new/TRANSPORT_AND_HISTORY.md.

Exposed the unchanged flux as a helper and added optional chemical-potential and
lagged-phase XDMF exports, so transport can be inspected with the actual mobility
used by the discrete solve. Archived residual/Jacobian checks and small paired
export checks pass. No new production run requested solely for these diagnostics.

### Partial-cell history sensitivity experiment implemented

Added explicitly selected local_inherit policy: growing cells inherit their own
retained Cu history; previously empty cells remain virgin. Existing defaults and
ordinary pilots remain unchanged. History budgets now separate removal, assigned
history on growth, and subsequent plastic loading. Small prescribed equal-volume
tilt/reversal tests pass and demonstrate that the policies can diverge on regrowth.
Neither rule is physically validated or asserted to bound the true solution.

Added --study history for a controlled paired phase/mechanics comparison at the
same dt and physical update times. Next requested user study is10 s on the existing
practical mesh, rather than another long temporal refinement. See RUNNING_THE_MODEL.md.

### History-policy pilot reviewed (2026-11-03)

`runs/history_policy_10s_20261102_225436` completed both10 s cases in3.06 minutes
without rejection. Surface difference is numerical precision (max1.88e-12 nm).
However, local_inherit assigned ZERO accumulated plastic history to gained Cu at
all20 updates. The actual trajectory did not activate the distinguishing closure;
near equality therefore does not validate policy equivalence. Both rules processed
about0.05456% cumulative cell-volume gain/loss. The prescribed reversal test still
provides the only positive activation check so far.

Added an automatic activation/budget section to review_feedback_study.py. Retain
existing exploratory default; no production-policy change or longer repeat is
justified by this result. No additional user simulation requested in this review.
Physical history-transfer interpretation remains unresolved and documented.

### Regrowth activation screen

Saved graph audit finds refilling of initial volume in both10 s and100 s runs,
starting at1 s: cumulative0.001844% and0.009184% of initial Cu volume, respectively.
The10 s policy test nevertheless assigned no plastic history. Thus regrowth alone
does not establish overlap with plastified retained Cu. Existing100 s snapshots
cannot answer that overlap question retrospectively. No longer repeat requested.

Added `growth_overlap` diagnostics to partition gained cell volume by old occupancy
and old plastic state and report potential local-history assignment even under
the virgin policy. Analytical graph checks and small mechanical budget checks
verify the new diagnostics without changing constitutive defaults. Review:
new/verification_results/REGROWTH_REVIEW.md.

### Small prescribed-geometry history replay completed

Replayed20 saved100 s geometry updates with12x12 mechanics and four thermal load
increments, comparing virgin and local-inheritance closures. No phase solve.
Local inheritance activates in12 sampled updates; largest displacement difference
0.002566 nm, equivalent plastic strain difference0.0009812, and relative Cu energy
difference0.003058%. Budget, yield, identical-geometry and input-state checks pass.
Artifacts: runs/history_replay_small_20261103.

This is a positive diagnostic activation case, not the original80x80 evolution.
Activation first appears at sampled source time5.5 s here, whereas the actual10 s
policy study was inactive. Coarse resolution/path sampling can change activation;
do not infer that the production trajectory activates at that time or that these
numbers bound its uncertainty. Defaults unchanged; no new user run requested.

### Replay confounders separated (2026-11-04)

Four small prescribed-geometry cases isolate mesh(8 vs12), update selection
(20 vs4), and initial thermal increments(4 vs40). All use the same10 s source
geometry; no phase solve. Skipped updates delay observed activation and change
its magnitude. Both small meshes activate;40 thermal increments do not remove
activation at12x12. Largest displacement-policy differences range0.00436–0.00707 nm
for full-path small-mesh cases. These are mechanics-only differences, not changes
to the prescribed phase surface or uncertainty bounds for80x80 production runs.

Replay controls are now explicit command options with source hashes and saved
source-time selection. Small regression checks passed. Decision: use coarse
replays only as implementation/activation checks; no constitutive default change,
fine-mesh request, or new production run justified by these results. Report:
runs/replay_controls_20261104/ANALYSIS.md.

### Attachment-reference state clarified

Primary-literature/code review distinguishes zero plastic history from zero
stress at attachment. Current virgin growth retains the original reference
configuration and thermal strain. A stress-free-at-attachment alternative requires
a separate reference-strain tensor; it cannot be inserted into traceless J2
plastic strain. Added isolated analytic tests demonstrating this and the stored
energy lost when distinct linear-elastic histories are averaged. Tests pass;
examples are manufactured constitutive states, not measured simulation errors.

Design/requirements documented in new/ATTACHMENT_STATE.md with primary sources.
Defaults and production mechanics remain unchanged. Next step is a material-point
state prototype retaining separate old/new material groups before integrating
any optional attachment closure into FEA. No user simulation requested.

### Separate attachment-state material-point prototype

Implemented new/attachment_point.py, isolated from production FEA/phase solvers.
Old/new Cu groups retain distinct reference offsets, plastic strains and hardening
histories, with independently weighted stress and stored elastic energy. Explicit
original-reference and stress-free-at-attachment options are available only in
this prototype. No averaging/merging or implicit material-removal policy.

Prescribed-strain thermal, elastic and J2 load/unload tests pass, including
single-group analytic return mapping, volume weighting, tracelessness, hardening
monotonicity, yield checks, immutable/discardable trial states and explicit removal.
This is a constitutive implementation benchmark, not a physically validated
attachment law or an integrated two-way simulation. Next gate: small equilibrium
benchmark before optional FEA integration. No new production run requested.

### Separate-state equilibrium benchmark passed

Added new/validate_attachment_equilibrium.py, a one-affine-element force balance
with zero lateral strain. Distinct attachment states yield their expected elastic
responses: original-reference growth changes equilibrium displacement, while
stress-free-at-current-strain growth preserves the birth equilibrium and adds
subsequent stiffness. Thermal response and elastic energy-force consistency agree
with analytic values. Plastic/reverse loading and failed-equilibrium rollback
checks pass with independent cohort histories.

This is a scalar equilibrium benchmark, not a spatial FEniCS implementation or
physical Cu attachment validation. Production FEA, phase coupling and constitutive
defaults remain unchanged. Next implementation gate: spatial FE patch comparison.
No production simulation requested from the user.

### Spatial attachment cohorts integrated with phase feedback (2026-11-04)

Completed the first spatial FEniCS implementation of separate Cu attachment
histories and connected it to actual phase/mechanics updates. Independent cohort
stress and energy are retained through equilibrium; accepted state survives
failed mechanical solves and failed coupled trials. Native J2 agreement,
identical-cohort splitting, stress-free birth, proportional removal, stale/cap
rejection and coupled retry checks pass. Existing fractional mechanics and
feedback-loop regressions pass as well.

A reproducible two-case 0.1 s demo is saved in
runs/attachment_cohort_verified_20261104, including phase/energy ParaView files,
final mechanics and cohort fractions, CSVs, comparison.json and analysis.zip.
The deliberately small meshes complete in seconds; no fine/long run was used.
Four steps per case, five cohorts, no rejected steps, mass drift below 2e-15.
The surface difference between birth assumptions is only 3.36e-6 nm maximum;
this short coarse run does not validate either physical assumption.

The native calibrated/default path remains unchanged. The optional cohort path
has a strict eight-cohort demo cap, hypothetical local birth/removal rules, no
history advection and no validated thermodynamic transport closure. Next work
is selecting and testing that physical rule, not declaring the full anneal or
bond-formation model complete. See new/ATTACHMENT_STATE.md. No user run required;
run_attachment_demo.py provides an optional reproducible small demonstration.

### Cohort stored-energy transfer audit passed

Every new cohort proposal now reports separate before-transfer, removed, birth,
prepared and equilibrated Cu elastic energies, plus individual cohort totals.
A small-mesh growth/removal/regrowth cycle passes for both attachment references:
six equilibrium solves, yield consistency, exact energy partition to roundoff,
and agreement between cohort sums and solver Cu energy. The original-reference
birth adds elastic energy; stress-free birth adds zero before equilibration.
This is bookkeeping of stored elastic energy, not a closed thermodynamic or
plastic-dissipation balance. See new/verification_results/cohort_energy.json.
No long or fine-mesh run was needed. The physical birth/transport rule remains
open; a total-energy decrease alone cannot establish its validity.

### Residual-void sensitivity checked

Fixed cohort continuation to retain the initial residual-void stiffness instead
of silently reverting a nondefault value to 1000 Pa. Existing 1000 Pa demos are
unaffected. Both attachment choices pass prescribed growth/removal/regrowth at
100/1000/10000 Pa on the 8 and 12 mechanics meshes: 36 updates plus 12 no-op
checks. Maximum displacement difference versus the same-mesh 1000 Pa baseline
is 7.76e-9 nm; relative Cu-energy difference is at most 1.45e-9. No sensitivity
is resolved at current solver settings in this test. Coupled regression passes.

This rules out no general attachment mechanism: magnitude of the same void law
was varied, not its extension rule or material-history transport. Those remain
the next physical-model questions. The sweep took about 134 s; no long anneal
or fine mesh was used. Report: new/verification_results/attachment_void_sensitivity.json.

### Birth-reference extension uncertainty exercised

Added the opt-in `nearest_cu_strain` sensitivity: new virgin Cu in empty cells
uses the nearest existing Cu total-strain reference instead of local void
strain. It is not locally stress-free, does not transport plastic history and
is not a validated attachment rule. Defaults remain unchanged.

Both references pass the small prescribed geometry cycle on mechanics meshes
8 and 12. Maximum displacement differences inside the initial Cu region are
0.00163 and 0.00112 nm; all-domain maxima (including artificial void) are
0.00808 and 0.00897 nm. Cu-energy differences reach 0.0353% and 0.0264%.
Thus birth-reference choice produces a numerical sensitivity that was absent
when only void-stiffness magnitude was varied. This is not a converged anneal
prediction or evidence that one birth rule is correct. All 12 updates satisfy
equilibrium/yield/energy-transfer checks; the coupled regression also passes.
Report: new/verification_results/attachment_extension.json.

Next physics gate remains a justified birth/transport law with energy/work
accounting; further calibration alone cannot choose between these assumptions.
No user simulation is needed at this stage.

### Plastic-work and hardening accounting verified (2026-11-05)

Cohort updates now report endpoint plastic work separately from elastic energy,
with an explicit quadratic hardening-energy convention and an identified
endpoint-integration excess. Per-cohort work identities and nonnegativity checks
pass for all three birth references across nine small spatial updates; the
four-step coupled regression and rollback checks also pass. Mechanics and phase
forcing are unchanged; no heat source has been introduced.

In the manufactured first growth step, original-reference birth produces about
1.41e-17 J of endpoint plastic work, nearest-Cu-reference birth about 9.85e-18 J,
and local stress-free birth negligible work at numerical precision. These are
small-mesh test results, not measured Cu dissipation. The calibrated hardening
curve does not by itself identify physical stored-energy or heat fractions.

Next closure work must account for energy/work carried by material transfer
and its relationship to phase chemical potential. The current elastic transfer
and plastic increment budgets are separate verified pieces, not a closed
coupled thermodynamic model. No user production run is needed.

### End-to-end energy audit and variational coupling milestone (2026-11-11)

The resumed work completed the phase potential audit: its derivative matches the
actual residual, and six short frozen/two-birth-reference cases record separate
phase, FEA, transfer and plastic-work budgets. The inherited negative W-based
potential is not the positive FEA energy. Saved audit: runs/energy_audit_20261106.

Implemented a distinct energy-derived coupling core: exact graph/fraction
Jacobian, transpose column-mass transfer, and consistent phase mass-matrix
projection of the mechanical energy derivative. The complete derivative agrees
with fully re-equilibrated FEA directional differences to 2.89e-6 relative error
at the smallest tested perturbation. This now drives real phase-field evolution
in run_variational_demo.py, with frozen retained cohort histories.

The saved four-step run through 0.001 s decreases the recomputed interface/wall
plus elastic benchmark energy at every accepted step, conserves phase mass to
5.89e-15, and completes in seconds on small meshes. An injected post-FEA failure
retries identically to an uninterrupted smaller-step run. The original archived
weak-form regression passes. Results: runs/variational_verified_20261111.

This is an optional variational elastic benchmark, not yet the complete plastic
transport/birth model. It uses a slightly perturbed initial geometry to avoid
cell-edge derivative kinks, rejects unsupported new cells, and holds intrinsic
histories fixed. Next: cell-edge/birth transport derivatives, then plastic-work
integration. The calibrated default remains unchanged. No new user run required.
See new/VARIATIONAL_COUPLING.md for equations, scope and evidence.


## Regularized plastic two-way milestone (2026-11-11)

The optional `run_variational_demo.py --regularized --plastic` now starts from
the original nominal Cu graph and supports cell-edge crossings and occupancy
in initially empty cells. A conservative C1 occupancy integral uses a specified
smoothing half-width (0.2 nm by default); it preserves graph volume without
refining the mechanics mesh. This changes the subcell representation, so it is
not identical to the sharp calibration geometry.

J2 histories now evolve during phase steps. The mechanical derivative comes
from the re-equilibrated incremental potential
`elastic energy + integral(f * (H*p_new^2/2 + Y*(p_new-p_old)))`.
Here f is occupancy, H is the isotropic hardening modulus and Y the initial
yield stress. The quadratic stored-hardening and Y*Delta_p dissipation split
is an explicit modeling convention. Transpose geometry/column maps and a
consistent phase mass solve transfer this derivative to chemical potential.
Before the next step, the derivative is recomputed relative to the newly
accepted histories. Rejected proposals do not commit any history.

Four updates through 0.001 s completed in about seven seconds using mechanics
8x8 per main layer and phase 20x44. Each update satisfied new stored energy
plus plastic dissipation <= prior stored energy. Maximum phase mass drift was
2.01e-15; the original Cu yield violation was below 1 Pa. The full incremental
energy derivative matched finite differences to 4.04e-7 relative error.
Injected-failure recovery matched an uninterrupted smaller-step run.
Results: `runs/regularized_plastic_verified_20261111`.

Widths 0.1/0.2/0.4 nm produced similar short-run phase fields, but mechanical
chemical-potential vectors differed by approximately 10.4% and 12.7% from the
0.2 nm case. This is a sensitivity result, not convergence or calibration.
See `runs/regularized_plastic_width_study_20261111`.

The remaining major physical closure is history transport: histories stay in
spatial cells, persist after removal, and are reused on regrowth; initially
empty cells start virgin. They do not advect with diffusing Cu. This is an
explicit mathematical benchmark, not a validated transport/birth law. Frozen
elastic comparison cases exceeded the original Cu yield surface by roughly
300 MPa, which is why evolving plasticity matters here. No heat PDE, creep,
contact or bond formation has been added. The 22 C reference is still unverified.

Next: test and select physically justified transport of plastic strain and
stored energy, then establish width/time/mesh sensitivity before promotion to
long anneals. The calibrated default remains unchanged. No production run is
needed from the user for this milestone.


### Working 100 s coupled workflow (2026-11-11)

Generalized the restricted variational driver into `run_model.py coupled`:
configurable duration, successful-step growth with rejected-step reduction,
visual-save interval, accepted-step cap, progress/status files and failure
archives. Browser playback shows the saved phase field and the separately
labeled mass-equivalent reference geometry. The calibrated static entry point
is preserved. Runs do not support restart yet.

A first 100 s attempt stopped at 29.28 s when Cu reached the old mechanics
ceiling. Added optional 50 nm empty headroom (four rows), with physical
SiO2 still ending at 1000 nm. Default ReferenceGeometry headroom is zero;
the new coupled command enables it. Original baseline checks pass, and the
incremental-energy derivative also passes on the extended domain.

The extended run reached 100 s in 55.9 wall seconds: 119 accepted updates,
zero rejections, phase mass conserved to roundoff, energy plus dissipation
accepted at every update. Reference graph changes span -6.115 to +6.097 nm.
Phase extrema are about -0.019 and 1.018 at the end; the existing polynomial
phase model does not enforce bounds. The display clips colors only, not the
solver field. Results: runs/coupled_headroom_100s_20261111.

The next practical work is interpreting the coupled results and checking
sensitivity against intended experiments/ANSYS conditions, using this working
workflow. Physical history transport, smoothing, spatial accuracy, the thermal
reference and eventual contact remain model-development questions rather than
prerequisites for running this explicitly scoped experimental model.

The matching 0.5 s maximum-step run also reached 100 s (217 updates, zero
rejections, 79.7 wall seconds). Compared with the 1 s maximum-step run, the final
reference graph differs by 0.0545 nm RMS and 0.1322 nm maximum. This pairwise
check is not convergence proof. Use the 0.5 s cap for routine exploration.
Saved phase/geometry playback: runs/coupled_100s_dt05_20261111/evolution.html.
Workflow integration checks cover adaptive growth, energy/dissipation balance,
visual exports, output protection and diagnostic retention on a step-cap failure.


### Mechanical feedback effect quantified (2026-11-12)

Added `--driving-mode two-way|frozen|none`. All start with thermally deformed
geometry and retain evolving diagnostic FEA/plastic histories. Frozen holds the
initial variational force fixed; none removes mechanical phase forcing. Neither
is the legacy sampled-W law. Their acceptance potentials match their respective
phase equations; passive mechanical stored energy is not forced to decrease.

Matched 100 s cases all took 217 accepted steps, zero rejections, the same time
grid, and maximum mass drift below 8e-15. Relative to evolving feedback:
frozen differs by 0.3807 nm graph RMS / 0.8296 nm maximum; no-force differs by
0.2827 nm RMS / 0.6121 nm maximum. Initial phase differences are at most 9e-12.
The earlier two-way time-step pair differed by 0.0545 nm RMS, so the measured
feedback effect exceeds that particular temporal sensitivity. This does not
establish spatial convergence or experimental accuracy.

The no-force case still has approximately -6.07 to +5.90 nm graph motion.
Thus interface/wall driving accounts for most motion in these runs, while
mechanics modifies the shape. Coarse-mesh spatial oscillations must not be
interpreted as established physical surface patterns. The plotted graph is
mass-equivalent reference geometry, not displacement or a contour.

Results: runs/coupling_effect_100s_20261112. Regression checks preserve the
saved default two-way solution, verify the common first step, fixed/zero force
behavior, mass conservation and driving-energy decrease. No user run needed.


### Efficient surface mesh and corrected interpretation (2026-11-12)

Added phase mesh controls independently of mechanics, plus optional concentration
of existing rows in phase z=450–550 nm. The 30x66 surface layout has 40 rows in
that band (2.5 nm vertical spacing), 3,960 triangles; 40x66 has 5,280 triangles.
Both complete 100 s with 217 updates, zero rejected steps, mass drift below
1e-14, and stored-energy/plastic-dissipation acceptance. Runtime was roughly
87–99 seconds for these runs; timings include differing concurrent workloads.

Large oscillations in the 20x44 result disappear on better-resolved phase meshes.
20x44 versus uniform 30x66 differs by 2.644 nm RMS; thus earlier feedback-effect
numbers from the 20x44 controls are not spatially established. Surface-focused
30x66 versus 40x66 differs by 0.0998 nm RMS / 0.3664 nm maximum. Final phi
overshoot shrinks from about 1.9% to 0.13% / 0.076%, respectively. This supports
using the surface layout for exploration, but does not establish vertical or
mechanical mesh convergence, transport validity or quantitative calibration.

RUNNING_THE_MODEL.md now uses the surface-focused 30x66 layout explicitly.
Legacy defaults remain for reproducibility and quick workflow checks. Results:
runs/phase_mesh_review_20261112; playback in runs/coupled_surface40_100s_20261112.
Next: reassess feedback on the improved layout and establish an affordable
numerical baseline before adding contact/bond formation or interpreting predictions
quantitatively. No user simulation is needed for these completed comparisons.


### Milestone 4 first slice: coupled research studies (2026-11-12)

Implemented run_study.py, an explicit case manifest, three physical controls,
separate thermal/phase/reference-graph diagnostics, initial/final mechanical
XDMF fields, summary CSV and research plots. Temperature now consistently drives
both thermal loading and existing Arrhenius kinetics. Defaults and constitutive
constants remain unchanged; no temperature-dependent material data are claimed.

The five-second 200/250/300 C study completed (27 updates each, no rejections).
Initial center uz was 1.724/2.547/3.626 nm; maximum positive subsequent phase
contour changes were 0.431/0.699/1.116 nm. These different quantities must not be
summed as a validated contact surface. Mass drift remained below 1.2e-14 and
incremental energy/dissipation acceptance passed. Default regression and a
zero-diffusion stationary-phase check passed. Results:
runs/temperature_screen_20261112. See RESEARCH_ROADMAP.md for current priorities.
