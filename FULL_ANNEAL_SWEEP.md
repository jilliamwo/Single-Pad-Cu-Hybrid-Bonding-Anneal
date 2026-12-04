# Full-anneal one-factor study

The requested first study has **12 cases**, each a 7000 s isothermal hold. This is a sensitivity study of the current free-pad model, not a thermal ramp, contact simulation, or experimental validation.

| Group | Cases |
|---|---|
| Baseline | 250 °C, SiO2, flat, 3.5 nm rim recess |
| Temperature | 200 and 300 °C |
| Dielectric | SiCOH, SiCN, PolyimideA, PolyimideB, BCB |
| Shape | Center dished −3.5 nm; center protruded +3.5 nm |
| Rim recess | 1 and 7 nm, flat |

All cases vary one physical factor from the baseline. Shape uses `z(r)=1000-recess+A[1-(r/250)^2]` in nm, with A the center offset. The fixed-rim shape changes Cu volume by π R² A/2 analytically. The mechanics uses a 41-point piecewise-linear representation, so its integrated volume is slightly different; actual initialized Cu volume is exported. “Protruded” means relative to the rim, not necessarily above the dielectric after loading.

Shaped Cu is initialized as smooth conservative fractional occupancy before the four-increment thermal loading solve. The resulting shaped-surface displacement and plastic history initialize the phase field and evolving mechanics. Flat cases retain the previous initialization. No initial shape is added after thermal loading. The shared numerical occupancy half-width is 0.2 nm. Initial reference profiles and thermally shifted profiles are exported separately. During evolution, the phase contour retains the existing reference-radius/vertical-shift convention; it is not a fully deformed contact surface.

Cu properties and Ta/TaN effective wall energy remain fixed. Dielectric E, nu and CTE are declared constants from the archived comparison, not newly calibrated temperature-dependent data. Polymer creep, viscoelasticity, degradation, explicit liner mechanics, and grain evolution are absent. The 22 °C stress-free temperature remains an assumption. The results can compare model sensitivities but cannot establish absolute real-device bonding predictions.

## Run

From the repository root:

```sh
conda activate fenicsx-env
python run_study.py --design studies/full_anneal_ofat.json --output runs/full_anneal_ofat_local
```

Do not run this from `base`, which lacks UFL. Keep the laptop awake and connected to power. The study runs sequentially in separate processes; logs are `runs/full_anneal_ofat_local/<case>.log`. Inspect `status.json` for the active case and `cases/<case>/progress.json` for simulated time. No finer mechanics or phase mesh is introduced. The previous 250 °C baseline took about 11 minutes, but 300 °C and different materials may take longer; that is not a guaranteed per-case runtime.

```sh
python run_study.py --design studies/full_anneal_ofat.json --output runs/full_anneal_ofat_local --resume
```

Resume skips completed cases only after checking the design and source fingerprints, and rechecks their energy/mass diagnostics. It does not restart the state inside an interrupted anneal. Incomplete directories are preserved: move the affected `cases/<name>` outside `cases/`, then resume to rerun that case from zero. Changed source files require a new output directory so a study does not silently mix implementations.

## Analyze and visualize

After all cases complete:

```sh
python new/review_full_anneal_study.py runs/full_anneal_ofat_local
open runs/full_anneal_ofat_local/comparison_temperature.png
open runs/full_anneal_ofat_local/cases/baseline/evolution.html
```

Four comparison PNGs separate temperature, dielectric, shape, and recess effects. Each shows center history, final radial profiles, and thermally initialized profiles. `summary.csv` and `validated_analysis.json` provide final height, peak location, center dip/recovery, initial Cu volume, energy, plastic dissipation, mass drift, and runtime. Recovery times are sampled at output intervals, not precise event roots. The summary “above original top” uses the flat rim plane; for shaped cases the center's own initial reference height also includes A.

Open `cases/<case>/phi.xdmf` in ParaView with its associated HDF5 file for the phase field. `mechanics_initial.xdmf` and `mechanics_final.xdmf` show mechanical fields; mechanics coordinates are normalized by 500 nm, displacement in metres, stress in Pa. The HTML viewer animates saved phase contours and phase fields without ParaView.

Send `runs/full_anneal_ofat_local/analysis.zip` for analysis. That archive contains numerical tables, configuration and source provenance; keep the entire run directory for HDF5 fields and browser playback. Figures generated later are outside that pre-existing archive.

## Essential gates

`studies/full_anneal_ofat_check.json` exercises all twelve cases for 1 s first. Completed-case summaries require full requested time, finite final contours, mass drift ≤1e−10, and the mode-appropriate saved energy/dissipation inequality. These are integration gates, not mesh convergence or material validation. The 5 s maximum step is supported by the previous baseline time-step comparisons; at 300 °C it is reduced by the Arrhenius kinetic-rate ratio. Adaptive rejection remains active, but energy acceptance alone does not prove temporal accuracy. Follow-up time-step checks should target sensitive/extreme completed cases before quantitative research conclusions.

## Extension: 350 °C and diamond (2026-11-24)

`studies/full_anneal_extension.json` adds two 7000 s OFAT cases without modifying completed datasets: Diamond at 250 °C and SiO2 at 350 °C. Both use the flat 3.5 nm recess. Total distinct scenarios across the original and extension studies: 14. The 350 °C maximum time step is 0.243918 s, scaled by the Arrhenius rate; about 28,700 steps are expected, so this case can take several hours. This is a numerical-control adjustment, not a second physical factor.

Diamond uses E=1050 GPa, nu=0.1 and alpha=1.07e-6/K, from the Element Six CVD Diamond Handbook (2024), physical properties and thermal properties sections: https://e6cvd.com/media/wysiwyg/pdf/Diamond_Handbook_2024.pdf . It is an isotropic, constant-property approximation. The quoted CTE is at 300 K; the handbook explicitly shows it increasing with temperature. Holding it constant is a provisional sensitivity assumption, not an integrated high-temperature thermal-strain model. The Ta/TaN effective wall remains unchanged. Diamond's high thermal conductivity has no effect on the present prescribed-uniform-temperature calculation.

Reference radius is the undeformed radial coordinate, 0 at the axis to 250 nm at the Cu rim. Baseline/recess1/recess7 all begin flat at global z=996.5/999/993 nm, respectively, before thermal loading. They do not contain a prescribed protrusion. Shape sensitivity is a separate comparison.
