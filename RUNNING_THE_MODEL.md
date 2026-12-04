For the 12-case full-anneal temperature/material/shape/recess study, see [FULL_ANNEAL_SWEEP.md](FULL_ANNEAL_SWEEP.md). The current background study is `runs/full_anneal_ofat_20261124`; do not start a duplicate unless desired.

# Running the model

## Full-duration free-pad scenario

Completed local results (no rerun needed to view):

- `runs/full_anneal_review_20261123/anneal_evolution.png`: center history,
  profiles, ridge migration and energy checks.
- `runs/coupled_7000s_dt5_20261123/evolution.html`: standalone browser playback
  with phase contours and phase-field animation.
- `runs/coupled_7000s_dt5_20261123/analysis.zip`: shareable numerical outputs.
- `runs/nonlinear_reference_7000s_20261123/nonlinear_evolution.png`: independent
  nonlinear versus small-slope capillary reference.

Open the browser playback on macOS with:

```
open runs/coupled_7000s_dt5_20261123/evolution.html
```

The nonlinear reference and coupled runs explore whether the center rises again
after its transient depression. This is an isothermal free-surface calculation,
not a bonded-pair/contact model. The inherited Ta/TaN wall energy, 22 C stress-free
reference, constant properties and local plastic-history approximation remain.

```
conda activate fenicsx-env
python run_model.py coupled --duration-s 7000 --max-dt-s 5 --save-interval-s 100 --output runs/free_pad_7000s_local
```

Use a fresh directory. This command uses the existing corrected 30x66 crossed
phase mesh; it does not refine the production mesh. The global default maximum
time step remains 0.5 s; 5 s is an explicit provisional long-run choice. At 300 s,
5 s versus 0.5 s steps differ by 0.0092 nm RMS/0.0174 nm maximum. At 1000 s, the
interpolated 5 s run differs from a 2 s reference by 0.0293 nm RMS/0.0546 nm maximum,
including output interpolation error. This does not establish full-duration time
convergence. Do not infer sub-0.05 nm physical accuracy from these runs.

`studies/free_pad_7000s.json` records the same long scenario. No restart support
is implied: the command starts a fresh hold. Updated `evolution.html` playback
defaults to saved phi=0.5 contours, thermal initial contours, and original-top
reference. Older runs without contour history retain the explicitly labeled
mechanics-graph view.

The corrected 100 s mechanical-driving comparison is available in
`runs/corrected_coupling_review_20261117/contour_coupling_effect.png`.
For a reproducible corrected 100 s study, use `studies/symmetric_100s.json`.
The next duration check can be run as:

```
python run_model.py coupled --duration-s 300 --save-interval-s 10 --phase-nr 30 --phase-nz 66 --surface-layers 40 --phase-diagonal crossed --energy-normalization physical_v1 --output runs/symmetric_300s_local
```

This starts a fresh 300 s hold, not a restart of the saved 100 s run. The mesh
stays at the corrected verification resolution. Treat results as provisional
model predictions with the inherited Ta/TaN wall energy, not validated bonding.

New `coupled` runs also default to a surface-focused 30x66 grid with symmetric
crossed triangles. This corrects the artificial center pit without changing
material parameters or equations. `--phase-diagonal right` is for historical
reproduction; existing study manifests pin it explicitly. Use
`studies/symmetric_baseline.json` for the corrected short study.
See [center transport audit](new/CENTER_TRANSPORT_AUDIT.md).

```
python run_model.py coupled --duration-s 100 --save-interval-s 5 --output runs/symmetric_100s_local
```

Use a new output directory. The already completed local verification is in
`runs/center_fixed_coupled_100s`; no user rerun is needed to inspect those results.

New `coupled` runs use corrected `physical_v1` energy normalization. Add
`--energy-normalization legacy_half_energy` only to reproduce archived results.
Pure-phase kinetics are unchanged; the FEA/phase energy balance is corrected.
Details and tests: new/PHYSICAL_NORMALIZATION.md.

For automated parameter studies, see [RESEARCH_STUDIES.md](RESEARCH_STUDIES.md).
Current development gates and scope are in [RESEARCH_ROADMAP.md](RESEARCH_ROADMAP.md).

## Working two-way model: run and view

For the coupled Cu/SiO2 model at 250 C, use:

```sh
conda activate fenicsx-env
RUN_DIR="runs/coupled_100s_$(date +%Y%m%d_%H%M%S)"
python run_model.py coupled --duration-s 100 --max-dt-s .5 --save-interval-s 1 --phase-nr 30 --phase-nz 66 --surface-layers 40 --output "$RUN_DIR"
open "$RUN_DIR/evolution.html"
```

`--duration-s` is simulated isothermal hold time. The initial 0.00025 s step
increases after successful updates, up to `--max-dt-s`; rejected steps are
reduced. FEA and phase exchange information at every accepted update.
`--save-interval-s` controls visual output spacing, not coupling frequency.
Energy and mass diagnostics are recorded every accepted update.

This command uses a deliberately small mechanics mesh: 8 radial cells and 8
cells per main layer, plus 2 recess rows and 4 empty rows above the dielectric.
The phase mesh has 30 by 66 cells, with 40 vertical rows near the surface.
The older default 20 by 44 mesh is retained for quick workflow checks but gives
strongly mesh-sensitive surface profiles. The surface-focused 100 s case took
about 99 seconds on the development machine; runtime is not guaranteed elsewhere.
The added 50 nm of space lets Cu rise above the dielectric; it does not increase
the dielectric height. `--headroom-nm` changes that numerical domain allowance.

The browser has a time slider and Play/Pause for the mass-equivalent mechanics
graph and saved phase field. The graph is not a displaced surface or phi=0.5
contour. ParaView remains available through `phi.xdmf` and its H5 companion.

Send `analysis.zip` for review. `status.json` and `progress.json` record whether
the requested duration was reached. Failed/interrupted runs retain accepted
history, failure details and an archive; they are not restart checkpoints.
Choose a new directory when rerunning. Do not overwrite earlier results.

This is a working experimental two-way model with J2 plasticity and explicit
local spatial history. It is isothermal, with no creep, contact or bond
formation. History does not advect with Cu; the 22 C stress-free reference and
0.2 nm smoothing half-width remain assumptions. The small mesh is useful for
workflow and qualitative exploration, not a converged quantitative prediction.
The original `run_model.py run` command still runs the calibrated static path.


## Runtime limit for future work

The completed 400 × 880 (0.625 nm) benchmark took multiple hours. At the user's
request, do not repeat it or propose still finer uniform meshes. Its configuration
`configs/model_mesh_finer_dt025.json` is retained for reproducibility only.
Use 100 × 220 for routine screening and at most 200 × 440 for selected accuracy
checks; reuse the completed benchmark to quantify sensitivity. Prefer saved-field
analysis and short tests before adding simulations. The finer working mesh is
still more costly, so this limit does not justify automatically launching long runs.


The active entry point is `run_model.py`. Mechanics lives in
`new/thermoelastic_solver.py` and `new/plasticity.py`; the surface-diffusion equations
live in `new/phase_field_solver.py`. `new/static_coupling.py` connects them.
The old script is retained under `old/` as an archived reference. Active commands,
output names, and solver names use **the model**.

## Start here

Run from a terminal:

```sh
cd "/Users/williamjo/VSCode/Single-Pad-Cu-Hybrid-Bonding-Anneal"
conda activate fenicsx-env
python run_model.py doctor
python run_model.py run --preset smoke --output runs/smoke
```

`doctor` reports the Python environment and verifies scientific imports.
SciPy was installed in `fenicsx-env` to support ANSYS linear interpolation.
If `conda activate` is unavailable in your shell, replace `python` in these
commands with `/opt/anaconda3/envs/fenicsx-env/bin/python`.
The workflow targets DOLFINx 0.10.0 and runs on **one MPI rank**; do not use `mpirun`.

The smoke preset uses a coarse mesh, four thermal increments, and only 0.1 s
of phase-field evolution. It checks installation and data flow; its shapes are
not converged physical predictions. All output directories must be new or empty.
Choose a new name when repeating a run; existing results are never overwritten.

## First simulations to send for analysis

Use the same phase-field settings with two sources of mechanical input:

```sh
python run_model.py run --config configs/model_baseline.json --duration-s 100 --output runs/native_100s
python run_model.py run --config configs/model_baseline.json --source ansys --duration-s 100 --output runs/ansys_100s
python run_model.py compare runs/native_100s runs/ansys_100s --output runs/comparison_100s
```

The first command solves native mechanics with Cu plasticity, then evolves the
surface for 100 s. The second imports displacement and elastic energy from
`old/ansys-results/250_500nm_3.5_SiO2.csv`, then runs the same phase-field model.
The comparison reports initial and final surface differences, plus differences
in the surface *change* from each run's own initial condition.

Send these three files, identified by their parent folders:

- `runs/native_100s/analysis.zip`
- `runs/ansys_100s/analysis.zip`
- `runs/comparison_100s/analysis.zip`

These contain settings, source snapshots, mechanics diagnostics, surface profiles,
solver histories, mass conservation, and logs. The comparison alone is not enough
for diagnosing a mismatch. Large visualization files are excluded from the ZIPs.

I will analyze transfer consistency, initial/final shape differences, mass drift,
phase overshoot, nonlinear convergence, and sensitivity needed before longer runs.

## Full-duration runs

After reviewing the short comparison, the equivalent 7000 s commands are:

```sh
python run_model.py run --config configs/model_baseline.json --output runs/native_7000s
python run_model.py run --config configs/model_baseline.json --source ansys --output runs/ansys_7000s
python run_model.py compare runs/native_7000s runs/ansys_7000s --output runs/comparison_7000s
```

These start fresh; the 100 s runs are not restart checkpoints. A terminal process
must remain running. ParaView can open `phi.xdmf` for time-dependent phase fields
and `static_energy.xdmf` for the transferred energy. Keep each XDMF file together
with its HDF5 file. Add `--no-fields` if only CSV/JSON diagnostics are needed.

## Controls and assumptions

`configs/model_baseline.json` contains editable settings. Copy it to a new file
for a controlled experiment and pass `--config your_file.json`. Explicit command
options override the JSON, which overrides the selected preset. Each run records
the fully resolved settings in its own `config.json`.

The baseline freezes the previously studied SiO2 case:

- Cu radius 250 nm; dielectric outer radius 500 nm; base thickness 500 nm;
  Cu top at 996.5 nm; dielectric top at 1000 nm.
- Axis `ur=0`, bottom `ur=uz=0`, outer boundary `ur=0`.
- Anneal temperature 250 °C. The 22 °C stress-free reference is an
  **unverified calibration assumption**, not an annealing run or a confirmed
  ANSYS setting. Change it with `--reference-c VALUE` once verified; the model
  records the value used. Changing it requires revisiting mechanical calibration.
- Cu J2 plasticity: initial yield 172.3 MPa and tangent modulus 517 MPa.
  Dielectric remains elastic; no unmeasured dielectric plasticity is introduced.
- Mechanics: 80 radial subdivisions and 80 per main vertical layer, plus recess
  rows; 40 quasi-static thermal load increments.
- Phase field: 100 × 220 triangular-cell subdivisions over 250 × 550 nm
  (nominal spacings 2.5 × 2.5 nm); interface-width parameter 5 nm.
- Initial/maximum phase time step 1 s, minimum 0.03125 s; failed nonlinear steps
  restore the last accepted state and reduce the time step.
- Surface diagnostics every 50 s; visualization every 100 s; final output always
  saved. Adaptive stepping can place intermediate outputs just after these times.
- Existing wall energy −0.651 J/m² and diffusivity factor 0.1 are retained.
  The mechanical calibration does **not** validate these phase-field parameters.

This is **static one-way coupling**. The model first ramps prescribed uniform
thermal loading, then transfers displacement and elastic energy once. Phase time
starts after that mechanical initialization. It does not yet solve transient
heat conduction, update mechanical equilibrium as the surface changes, introduce
contact, or model creep. It therefore does not reproduce every aspect of an
ANSYS transient thermal + transient structural analysis.

Mechanical coordinates use the bottom of the dielectric as z=0; phase coordinates
use the Cu bottom as z=0. Transfer subtracts 500 nm. The native energy is sampled
on the Cu side of material interfaces and set to zero outside reference Cu, then
interpolated into the phase-field P1 space. This is a frozen reference-coordinate
field, not a conservative remap or an energy recomputed on the evolving shape.
P1 interpolation smooths DG0 values near jumps. Its sensitivity remains to be
checked. The ANSYS path retains the archived initial-surface mask and linear
interpolation convention. `--ansys-interpolation nearest` is available as an
explicit sensitivity experiment, not an automatic fallback.

Reported center height relative to the dielectric subtracts the **deformed
inner edge of the dielectric surface**, not its nominal height. Mechanical
vertical displacement is already included in the initial phase surface and is
not added a second time. The extracted 0.5 contour can differ slightly from the
analytic initial shape due to mesh resolution; both are saved in
`initial_surface.csv`. Surface extraction scans phase z=425–550 nm; missing
crossings are recorded and prevent a misleading automated comparison.

A CSV does not encode its thermal history or constitutive settings. Changing
`temperature_C` does not change imported ANSYS mechanics. Supply a matching CSV
and verify its provenance before doing other-temperature comparisons. These
commands deliberately start with the calibrated SiO2 case; they do not establish
validation across all materials or temperatures.

For a controlled mechanics ablation, use `--no-plasticity`. `--source none` starts
from the nominal recessed shape with zero mechanical energy. These change the
physical input and should be treated as separate experiments.

## Interrupted or failed runs

A Python-level failure records `status.json`, a traceback in `run.log`, and an
archive. A PETSc exception first restores the accepted state and rebuilds the
solver once at the same time step. A repeated exception stops the run; ordinary
nonlinear non-convergence instead reduces the time step. Full PETSc messages
are kept in `solver_errors.json`, and `step_history.csv` records error codes.
On a rejected step the accepted surface and mass diagnostics are saved immediately.
At terminal solver failure, `last_accepted_state.npz` also saves mixed field values
for local diagnosis; it is not a supported restart file and is excluded from the
small ZIP. The last accepted step is recorded in `step_history.csv`; profiles are
available through the last measurement. After a force quit or machine restart,
rebuild the archive with:

```sh
python run_model.py package runs/native_100s
```

Send that archive even if the run failed. Packaging only needs standard Python.
A process killed outside Python may leave status marked `running`; the logs and
step history help identify where it stopped. Restarting into the same directory
is intentionally refused; use a fresh output directory.

## Implementation verification

```sh
python new/validate_model.py
python new/validate_model_recovery.py
```

This checks the coordinate translation, Cu-side sampling and void mask, and
compares the residual and Jacobian with the archived weak form. Short native
plasticity and ANSYS-driven runs were also exercised, including comparison and
ZIP creation. Full 100 s and 7000 s simulations are left for you to run.
The next numerical study after the first comparison is mesh/time-step sensitivity;
full feedback coupling comes after that baseline is understood.

## Rerun after the saved 44-second failure

The existing `runs/native_100s` stopped at 44 s with PETSc error 73 (a vector
read lock), not a reported SNES convergence failure. The original retry logic
reused the same solver while reducing dt and repeated the error. Its surface
CSV only reached t=0 because the measurement interval was 50 s; do not interpret
that file as the 44 s shape. Those original results have been preserved.

The new recovery path passed short fault-injection tests. The actual error was
not reproduced on a coarse 60-step test, so recovery of the full-size case still
needs this rerun. Use fresh directories:

```sh
python run_model.py run --duration-s 100 --output runs/native_100s_retry
python run_model.py run --source ansys --duration-s 100 --output runs/ansys_100s_retry
python run_model.py compare runs/native_100s_retry runs/ansys_100s_retry --output runs/comparison_100s_retry
```

Send the three `analysis.zip` files. If either simulation fails, send its ZIP
immediately; comparison requires two completed runs.

## Phase-field sensitivity study after the successful 100 s comparison

Use `runs/native_100s_retry2` as the existing baseline (dt=1 s, phase mesh
100 × 220). The study configurations keep mechanics at 80 radial subdivisions,
80 per vertical main layer, and 40 thermal increments; material properties,
interface width, wall energy, diffusivity, and the assumed reference temperature
are unchanged. Each run recomputes the same mechanical problem. No long study
simulations were run automatically.

First check time steps on the same phase mesh:

```sh
conda activate fenicsx-env
python run_model.py run --config configs/model_dt05.json --output runs/native_dt05_100s
python run_model.py run --config configs/model_dt025.json --output runs/native_dt025_100s
python run_model.py compare runs/native_100s_retry2 runs/native_dt05_100s --study time --output runs/time_1_vs_05
python run_model.py compare runs/native_dt05_100s runs/native_dt025_100s --study time --output runs/time_05_vs_025
```

Both initial and maximum dt are capped at the specified value, so automatic
step growth cannot undo refinement. Failed nonlinear steps may still reduce dt;
we will inspect accepted-step histories when interpreting the study.
Send the two new run archives and two comparison archives, or tell me when the
workspace results are ready. We will check whether the surface differences shrink
from the first pair to the second, especially at the Cu edge. Pairwise agreement
alone is not a proof of convergence.

Then check phase-mesh sensitivity at dt=0.5 s:

```sh
python run_model.py run --config configs/model_mesh_fine_dt05.json --output runs/native_meshfine_dt05_100s
python run_model.py compare runs/native_dt05_100s runs/native_meshfine_dt05_100s --study mesh --output runs/mesh_100_vs_200
```

This doubles subdivisions to 200 × 440 (nominal spacing 1.25 nm), with roughly
four times as many phase cells. It leaves the physical interface width at 5 nm.
If the time-step study shows 0.5 s is still too coarse, postpone this run and
prepare both meshes at the smaller step instead.

Mesh refinement changes both the phase discretization and the P1 representation
of the initial surface and frozen energy. Compare initial profiles as well as
final profiles and changes from each initial state. Mechanics itself is not
refined in this experiment. The comparisons report sensitivity, not an automatic
pass/fail or claimed convergence order. We want numerical uncertainty comfortably
below the approximately 0.052 nm native/ANSYS final-surface RMS difference before
interpreting that difference quantitatively.

`--study time` permits only initial/maximum dt differences; `--study mesh` permits
only phase mesh differences (visualization output may differ in either study).
The default `--study inputs` retains the existing mechanical-input comparison.
All studies require completed runs reaching the configured final time.

Validation of comparison isolation, including rejection of changed reference
temperatures and mixed mesh/time changes:

```sh
python new/validate_sensitivity.py
```

## Routine-mesh mechanical-energy ablation

Saved-field analysis shows the corner mismatch persists under denser sampling.
To assess the phase evolution's sensitivity to energy forcing, run:

```sh
python run_model.py run --config configs/model_energy_off_dt05.json --output runs/native_energyoff_dt05_100s
python run_model.py compare runs/native_dt05_100s runs/native_energyoff_dt05_100s --study energy --output runs/energy_on_vs_off
```

This uses the routine 100 × 220 mesh, dt capped at 0.5 s, and 100 s duration.
It retains native plastic mechanics and the same initial deformed shape. Only
energy forcing is disabled. `--source none` is not equivalent. The energy study
mode rejects changes to other physical/numerical settings. Its difference reports
the total effect of energy forcing; it does not directly measure the corner's
contribution or establish which source field is more accurate.

Optional small developer checks for the experimental mass-conserving transfer
(run inside `fenicsx-env`; these do not launch production simulations):

```sh
python new/validate_column_mass_transfer.py
python new/validate_feedback_loop.py --occupancy-mode fractional --transfer-mode column_mass
```

Reports are written under `new/verification_results/`. This transfers diffuse
phase-mass changes to a mass-equivalent mechanics surface, which can differ from
the plotted phi=0.5 contour. It is not enabled by `run_model.py run` yet.

## Short experimental two-way pilot

The separate pilot runner now exposes the fractional, mass-conserving feedback
path for a controlled interval comparison. The ordinary `run_model.py run`
command still uses static mechanics. Run from the repository root:

```sh
conda activate fenicsx-env
python run_feedback_pilot.py --output "runs/feedback_pilot_$(date +%Y%m%d_%H%M%S)"
```

This creates a unique output directory and runs two cases sequentially:

- Physical duration: 2 seconds each; fixed phase timestep: 0.25 seconds.
- Phase mesh: existing practical 100x220; mechanics: existing 80x80 per layer.
- Case `interval_1`: mechanics updates every phase step (0.25 seconds).
- Case `interval_2`: mechanics updates every two phase steps (0.5 seconds).
- Both cases start independently from the same native elastoplastic solution.
- Fractional occupancy, column-mass transfer, and explicit homogeneous
  virgin-at-reference mixing of new Cu history are enabled.

This is experimental. The 22 C stress-free temperature remains an unverified
ANSYS-reference assumption. The study measures update-interval sensitivity, not
physical validation. A two-second duration bounds the number of solves; runtime
still depends on mechanical convergence. It does not use the expensive fine
phase mesh.

On success, `comparison.json` reports final contour differences, sampled energy
differences, plastic-history differences, volume drift, and timings. Both cases'
full diagnostics and a code snapshot are included in the single `analysis.zip`
whose path is printed at completion. Send that archive for analysis. Large field
files are omitted in the routine pilot. On failure or Ctrl-C the runner saves a
failure status and packages available diagnostics; send that archive rather than
increasing mesh resolution or repeatedly changing numerical parameters.

This study intentionally disables timestep reductions: a failed step stops the
pilot so the cases cannot silently use different time discretizations. Existing
nonempty output folders are never overwritten.

For an optional tiny installation/workflow check only:

```sh
python run_feedback_pilot.py --smoke --output "runs/feedback_smoke_$(date +%Y%m%d_%H%M%S)"
```

The smoke mode uses a coarse mesh and 0.1 seconds, and is not a physical result.

The completed 2 s pilot showed small update-interval sensitivity. To extend the
same comparison to 10 s without changing either mesh or timestep:

```sh
conda activate fenicsx-env
python run_feedback_pilot.py --duration-s 10 --output "runs/feedback_10s_$(date +%Y%m%d_%H%M%S)"
```

This runs 40 phase steps per case and 40 versus 20 mechanics updates. Share the
single printed `analysis.zip`. The duration must be a positive multiple of 0.5 s
so both interval cases update mechanics at the final phase time. A 10 s comparison
is the next check; the 2 s result alone does not establish long-time sensitivity.

## Measure the effect of mechanics feedback

The 10 s interval pilot completed without rejected steps and showed only
0.000090 nm maximum surface difference between 0.25 and 0.5 s updates. The next
controlled comparison uses the provisional 0.5 s interval versus frozen initial
energy, with the *same* initial energy mapping in both cases:

```sh
conda activate fenicsx-env
python run_feedback_pilot.py --study feedback_strength --duration-s 10 --output "runs/feedback_effect_10s_$(date +%Y%m%d_%H%M%S)"
```

This runs two 10 s cases on the same practical meshes and fixed 0.25 s phase
steps: `interval_2` updates mechanics 20 times; `frozen` never updates mechanics.
The frozen case still uses the experimental initial column-coordinate energy
mapping, so it is not identical to the legacy static CLI's transfer convention.
Initial surface and energy arrays are checked for exact equality. The comparison
is updated minus frozen; energy relative L2 is normalized by the updated case.
Frozen-case plastic history remains at initialization, and its contour-to-mass
geometry discrepancy is not evaluated (reported null). Both cases and source
snapshots are included in the printed analysis.zip. Send that archive afterward.

The completed 10 s feedback-effect study found a 0.01056 nm edge difference
(0.001763 nm RMS), larger than update-interval sensitivity but small compared
with total edge motion. Extend the same controlled comparison to 100 s:

```sh
conda activate fenicsx-env
python run_feedback_pilot.py --study feedback_strength --duration-s 100 --output "runs/feedback_effect_100s_$(date +%Y%m%d_%H%M%S)"
```

This uses the same 100x220 phase mesh and 80x80 mechanics mesh, 400 fixed phase
steps per case, and 200 mechanics updates in the feedback case. No refinement.
A rough estimate from the 10 s run is 18-20 minutes total; this is not a runtime
guarantee. Send the printed analysis.zip on completion or failure.

Saved paired studies can also be reviewed without running any simulation:

```sh
/opt/anaconda3/bin/python new/review_feedback_study.py runs/feedback_effect_10s_20261029_194735
```

This rechecks equal initial arrays and writes review.json and feedback_review.png.
It needs numpy and matplotlib; the workspace's base Anaconda Python has both.

## Visualizing annealing

ParaView remains the preferred full-field viewer. The pilot normally omits field
files; add `--write-fields --save-interval-s 1` to save a snapshot every simulated
second, independently of the solver timestep and mechanics-update interval:

```sh
python run_feedback_pilot.py --study feedback_strength --duration-s 100 --write-fields --save-interval-s 1 --output "runs/feedback_visual_100s_$(date +%Y%m%d_%H%M%S)"
```

Do not rerun a completed study solely to obtain its old surface movie: saved
surface_history.csv already supports that. Full phase fields cannot be recovered
from the contour CSV alone. For future field-enabled runs, each case contains:

- `phi.xdmf` plus `phi.h5`: evolving scalar phase field.
- `mechanical_energy.xdmf` plus `mechanical_energy.h5`: time-varying mapped energy
  actually supplied to the phase solver; piecewise held between mechanics updates.
- `static_energy.xdmf` plus its HDF5 file: initial energy only, retained for compatibility.

Open the XDMF file in ParaView and keep its companion HDF5 file in the same
folder. Use the time controls for playback. The phi=0.5 contour depicts the phase
surface. Coordinates are dimensionless reference radius and phase height; multiply
by500 for nanometers. The phase-height origin is shifted from mechanics z. These
are axisymmetric cross-sections, not full 3D meshes. The energy series is the
mapped phase-driving field, not a stress tensor or cumulative plastic work.
Temperature is constant in this model, so a heating-ramp animation is not available.
Full mechanical displacement/stress time-series export is not yet provided.

Large XDMF/HDF5 files are not included in the lightweight analysis.zip; keep the
original output directory if you want to revisit fields in ParaView.

A lightweight contour movie can be generated from existing results without any
FEA or phase solve (base Anaconda has matplotlib and Pillow in this workspace):

```sh
/opt/anaconda3/bin/python new/animate_surface.py runs/feedback_effect_10s_20261029_194735/interval_2 --output runs/feedback_effect_10s_20261029_194735/anneal_surface_repeat.gif
```

The output filename must be new. This shows actual sampled phi=0.5 contours,
with exaggerated vertical scale and an initial-contour reference; it does not
show internal stress or bond formation. Playback speed is illustrative, while
labels show simulated time. An existing movie is `anneal_surface.gif` in that run.

Each accepted feedback update now records `mechanics` diagnostics inside
`coupling_history.json`: physical Cu volume, Cu and total stored elastic energy,
maximum plastic strain, yield residual, Newton iterations, and mechanics solve
time. Energy/volume include the axisymmetric 2*pi factor and physical L0^3
scaling. Stored elastic energy excludes plastic dissipation and is not a total
thermodynamic energy balance; it need not decrease at each mechanics update.

The same records now contain `mechanics_surface` (dimensionless reference r,z).
`latest_mechanics_surface.csv` contains the latest accepted graph in nanometers,
using the full mechanics reference z origin. It is the mass-equivalent graph,
not the phase contour and not a newly displacement-shifted surface. Use recorded
update times to pair it with phase diagnostics. Frozen cases have no updated
mechanics graph/history. Existing runs without these new fields remain usable;
there is no need to rerun them solely to obtain the additional diagnostics.

## Two-way phase timestep sensitivity

After the completed 100 s feedback study, test phase timesteps at a fixed physical
mechanics-update interval:

```sh
conda activate fenicsx-env
python run_feedback_pilot.py --study time --duration-s 100 --output "runs/feedback_time_100s_$(date +%Y%m%d_%H%M%S)"
```

This runs two updated-mechanics cases on the existing practical meshes:

| Case | Phase timestep | Mechanics interval | Phase steps | Mechanics updates |
|---|---:|---:|---:|---:|
| dt_base | 0.25 s | 0.5 s | 400 | 200 |
| dt_half | 0.125 s | 0.5 s | 800 | 200 |

Initial geometry and sampled energy are checked for exact equality. Actual
mechanics-update times must match between cases. Each case saves its own
config.json; the root config is the base preset and study.json contains both
resolved configurations. Adaptive timestep reduction remains disabled, so a
failed case cannot silently change the comparison. Final differences are base
minus half timestep. Two timesteps measure sensitivity, not convergence order.

Field export is optional and off by default for this check. Both cases perform
mechanics updates, so this can take longer than the updated-versus-frozen pair.
There is no finer mesh or longer physical duration. Send the resulting analysis.zip.
A small workflow test is available with --smoke --study time instead.

New feedback histories include a `history_budget` with occupancy-weighted
accumulated plastic strain before redistribution, after redistribution, and after
mechanics. Use it to distinguish history removal/dilution from subsequent loading;
it is not a plastic dissipation or physical-history transport model.
To audit existing saved geometry without simulation:

```sh
/opt/anaconda3/bin/python new/audit_geometry_turnover.py runs/feedback_visual_100s_20261101_202156/interval_2
```

This writes geometry_turnover.json and CSV. It measures reference-graph volume
changes; prior per-point plastic histories cannot be reconstructed from these
surfaces. No production rerun is needed solely for this audit.

With --write-fields, new runs also export chemical_potential.xdmf and
transport_old_phi.xdmf (each with an HDF5 companion). These contain mu_new and
phi_old for the most recent accepted step, enabling inspection of the implemented
flux with its lagged mobility. The t=0 chemical potential is a zero initializer,
not a solved equilibrium. Saved intervals larger than dt omit intermediate flux
history. These are transport diagnostics, not a plastic-history evolution law;
see new/TRANSPORT_AND_HISTORY.md. Existing runs need not be repeated for them.

## Short plastic-history assumption comparison

To measure sensitivity to partial-cell history mixing, use the explicit study:

```sh
conda activate fenicsx-env
python run_feedback_pilot.py --study history --duration-s 10 --output "runs/history_policy_10s_$(date +%Y%m%d_%H%M%S)"
```

Both cases use the existing practical mesh, fixed dt0.25 s, and mechanics updates
at0.5 s. `history_virgin` is the existing virgin-Cu mixing assumption;
`history_local` lets added Cu inherit the current local history where Cu already
exists. Empty cells still start virgin. Initial geometry and energy are identical,
and physical update times are checked. Subsequent shapes may differ because the
mechanical energy changes. Per-case policies are recorded in study.json.

This is a10 s sensitivity experiment, not physical validation or a new default.
It does not advect history between cells. The history budget now reports the
weighted history assigned to gained Cu separately, so creation by this assumption
is not mistaken for plastic loading. Send the printed analysis.zip afterward.
No mesh refinement or100 s comparison is requested at this stage.

Optional inexpensive material-point check (no phase or FEA simulation):

```sh
python new/validate_attachment_point.py
```

Requires numpy. This tests an isolated prototype that keeps material attached at
different times in separate groups, including reference offsets and plastic
histories. Results go to new/verification_results/attachment_point.json. It does
not enable a new attachment law in run_model.py or run_feedback_pilot.py.

Optional isolated equilibrium check (numpy/scipy, no annealing run):

```sh
python new/validate_attachment_equilibrium.py
```

It solves a homogeneous axial force balance with zero lateral strain, testing
separate old/new Cu states, thermal response, plastic loading and rollback.
It does not enable the attachment prototype in the FEniCS or phase solvers.

## Small spatial attachment-cohort demo

This optional prototype compares original-reference growth with stress-free
attachment while retaining separate Cu reference/plastic histories. It runs
only 0.1 s on small meshes (mechanics 8 by 8 per main layer, phase 20 by 44).
It is a workflow demonstration, not a converged anneal or a new calibrated law.
The existing model command and defaults are unchanged.

```sh
conda activate fenicsx-env
python run_attachment_demo.py --output "runs/attachment_demo_$(date +%Y%m%d_%H%M%S)"
```

The command runs both cases, records configuration/source snapshots and
comparison.json, and prints the analysis.zip path. Share that archive for
analysis. It refuses a nonempty output directory. There is deliberately no
long-duration or fine-mesh option; the prototype retains separate cohorts and
stops at eight rather than silently averaging their histories.

Open each case's `phi.xdmf` and `mechanical_energy.xdmf` in ParaView to play the
four-step evolution. `final_mechanics.xdmf` includes final displacement (m), Cu
energy density (J/m3), and separate cohort fractions. Mesh coordinates use
500 nm normalization; phase z is measured relative to the Cu bottom. Keep each
XDMF file with its companion H5 file. The analysis archive contains diagnostics
and source, not the larger ParaView files.

Verification, if desired:

```sh
python new/validate_cohort_mechanics.py
```

Already completed and reviewed: `runs/attachment_cohort_verified_20261104`.
No new user simulation is required for this milestone. Birth/removal physics,
long-run scalability and quantitative convergence remain open.

Cohort runs now include `stored_energy_budget` in each coupling-history record.
It distinguishes energy added/removed during geometry transfer from the change
while re-equilibrating. This is stored elastic energy, not plastic dissipation
or a total thermodynamic balance. The small mechanics-only audit is available as:

```sh
python new/validate_cohort_energy.py
```

It has already passed; no user run is required.

To reproduce the bounded mechanics-only residual-void sensitivity audit:

```sh
python new/audit_attachment_void.py
```

This compares both attachment assumptions over a prescribed geometry cycle at
three void stiffnesses on two small meshes. It writes
`new/verification_results/attachment_void_sensitivity.json`. It does not run a
long anneal or establish the physical validity of either attachment rule.

The birth-reference sensitivity audit is also available:

```sh
python new/audit_attachment_extension.py
```

It compares the local empty-region strain with a nearest-existing-Cu strain
reference in a small mechanics-only geometry cycle. This alternative is not
locally stress-free and is not a validated material-transport rule. Results go
to `new/verification_results/attachment_extension.json`; model defaults remain
unchanged.

New cohort coupling records also contain `plastic_increment_budget`: endpoint
plastic work, a quadratic hardening-energy increment, yield-resistance work,
and the numerical endpoint-integration excess. These are diagnostics under an
explicit hardening-energy convention, not a predicted heat source. The existing
`python new/validate_cohort_energy.py` command checks the partition for all three
experimental birth references on a small mesh.

## Energy-derived two-way benchmark

The new optional driver uses the derivative of FEA energy, rather than sampled
Cu energy density, to drive the phase field. It runs a small, fixed-history
benchmark through 0.001 s; it is not the full plastic-transport anneal model.
It uses a slightly perturbed starting surface so the geometry derivative is
defined. The ordinary model command/defaults are unchanged.

```sh
conda activate fenicsx-env
python run_variational_demo.py --output "runs/variational_$(date +%Y%m%d_%H%M%S)"
```

The command saves energy_history.csv, summary.json, source/configuration,
analysis.zip and ParaView phi/chemical-potential fields. It refuses nonempty
output directories. Geometry, energy or mass violations reject the trial and
reduce the timestep, with strict limits; it will not silently invent birth
history or grow into unsupported cells.

To plot a saved run (numpy/matplotlib required; no FEA rerun):

```sh
python new/review_variational_demo.py runs/YOUR_RUN_DIRECTORY
```

Open `variational_overview.png`, or open `phi.xdmf` and
`mechanical_chemical_potential.xdmf` in ParaView with their H5 companions.
The analysis archive contains numerical diagnostics/source, not the larger
field files. To include a subsequently generated ANALYSIS.md in the archive:

```sh
python run_model.py package runs/YOUR_RUN_DIRECTORY
```

Already run and reviewed: `runs/variational_verified_20261111`. No user run
is necessary. Full-chain derivative and retry verification commands:

```sh
python new/validate_geometry_energy_gradient.py
python new/validate_variational_transfer.py
python new/validate_variational_retry.py
```

Limits and next gates are documented in `new/VARIATIONAL_COUPLING.md`.


## Small energy-derived plastic coupling benchmark

```sh
conda activate fenicsx-env
python run_variational_demo.py --regularized --plastic --output "runs/variational_plastic_$(date +%Y%m%d_%H%M%S)"
```

Runs four updates through 0.001 s on small verification meshes (seconds on the
tested machine). Choose a new output directory. `--half-width-nm 0.2` controls
conservative occupancy smoothing; this is not a calibrated physical length.
The optional driver evolves J2 plasticity and checks stored energy plus plastic
dissipation on acceptance. It does not change the default calibrated model.
Spatial plastic history is retained on removal/regrowth, not advected with Cu.

To plot a saved run using a Python environment with NumPy and Matplotlib:

```sh
python new/review_variational_demo.py runs/YOUR_RUN_DIRECTORY
```

Open `variational_overview.png`; ParaView can open `phi.xdmf` and
`mechanical_chemical_potential.xdmf` with their adjacent H5 files. Share
`analysis.zip` for numerical review. No additional run is needed now: the
verified results are in `runs/regularized_plastic_verified_20261111`.


## Compare what mechanical feedback changes

The coupled command now accepts `--driving-mode`:

- `two-way` (default): update the mechanical phase driving force after each
  accepted plastic FEA solve.
- `frozen`: hold the initial variational mechanical force fixed throughout
  phase evolution.
- `none`: omit mechanical forcing from the phase equation.

All three use the same thermally initialized geometry and still evolve passive
FEA/plastic histories for diagnostics. Thus `none` isolates mechanical phase
forcing; it does not remove initial thermal deformation. `frozen` is a fixed
variational force control, not the older ANSYS sampled-energy prescription.

For a new fixed-force comparison, for example:

```sh
python run_model.py coupled --duration-s 100 --max-dt-s .5 --save-interval-s 1 --driving-mode frozen --output "runs/frozen_100s_$(date +%Y%m%d_%H%M%S)"
```

Use a matching two-way run and substitute `none` for a phase-only driving
control. Keep other settings identical. Each produces its own browser playback.
`new/review_coupling_effect.py` takes the three run directories and `--output`
to create a comparison plot/report (requires NumPy and Matplotlib).

Energy acceptance follows the model actually being driven: stored energy plus
plastic dissipation for two-way; phase potential plus the fixed initial linear
mechanical potential for frozen; phase potential alone for none. The controls'
passive FEA energies are diagnostic and need not decrease. These comparisons
measure sensitivity to feedback, not physical calibration.


## Phase mesh controls without enlarging mechanics

The coupled runner accepts `--phase-nr` and `--phase-nz` (defaults 20 and 44).
`--surface-layers N` places N existing vertical rows in phase z=450–550 nm,
with the remaining rows spanning 0–450 nm. Zero retains the uniform layout.
The mechanics mesh is unaffected. For example, `--phase-nr 30 --phase-nz 66
--surface-layers 40` gives 8.33 nm radial spacing and 2.5 nm vertical spacing
near the surface, with 3,960 phase triangles rather than a globally fine mesh.
This layout is a sensitivity option, not a claim of spatial convergence.

Compare completed cases with `new/review_phase_mesh.py RUN1 RUN2 ... --output
NEW_REVIEW_DIRECTORY` in an environment with NumPy and Matplotlib. It permits
only phase mesh changes, compares at the same final time, and reports the
mass-equivalent graph difference. Initial diffuse-field discretization also
changes; the analytic initialization and nominal reference geometry are fixed.
