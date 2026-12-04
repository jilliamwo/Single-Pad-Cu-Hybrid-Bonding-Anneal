# Wall-driven groove and ridge: mechanism audit

The center-pit correction is described in [CENTER_TRANSPORT_AUDIT.md](CENTER_TRANSPORT_AUDIT.md).
This separate audit retains that correction and varies only the prescribed wall
energy. It does not fit a new interface property.

## Convention and provenance

The implemented parameter is

```
Delta_gamma = gamma_wall_void - gamma_wall_Cu
cos(theta_Young) = Delta_gamma / gamma_Cu_surface
```

The angle is measured through Cu at the vertical wall. With gamma_Cu_surface =
1.7 J/m², the current Delta_gamma = -0.651 J/m² gives theta_Young = 112.516°.
The corresponding local equilibrium outward surface slope is -0.41454.
Negative Delta_gamma makes wall–Cu contact more expensive than exposed wall,
so it favors a descending surface toward the wall. Conserved phase transport
redistributes the removed material into the pad, producing an adjacent ridge.

The source comments in `old/ch_pad_stage15_with_curvature.py:232` explicitly
identify this value with a TEM-derived **Cu/Ta–TaN** apparent angle. This audit
does not independently verify that experimental inference. The current FEA
uses Cu and SiO2; that does not establish the correct phase wall energy for a
bare Cu–SiO2 interface. A liner could be implicit in the wall energy without
being a separate mechanics domain, but that must be an explicit approximation.
The user subsequently confirmed a **Ta/TaN liner** between Cu and SiO2. Thus the
legacy interface identity is appropriate to retain. The liner is represented
only by an effective phase wall energy, not a separate mechanics domain or
diffusion pathway. Its presence does not independently validate the inherited
numerical energy or apparent-angle inference. No wall-energy value was changed.

This energy-based boundary formulation is consistent with the isotropic Young
condition in phase-field solid-state dewetting; see [Sharp interface limits of
an anisotropic phase field model for solid-state dewetting](https://www.sciencedirect.com/science/article/abs/pii/S2405896315001718).
That supports the mathematical convention, not the numerical value for this pad.

## Verification and controlled runs

`new/validate_wall_contact_angle.py` uses a manufactured tilted tanh interface
and differentiates the production wall energy. Its boundary traction cancels
the phase-gradient boundary term to below 2e-19 for negative, zero, and positive
wall preference. `validate_phase_energy.py` independently checks the signs of
the production residual against energy variation. Both pass.

All following runs use the same crossed 30x66 phase grid, evolving two-way J2
mechanics, 250 C, 3.5 nm recess, physical energy normalization, and 10 s duration.

| Delta_gamma (J/m²) | Young angle | Center change (nm) | Edge change (nm) | Maximum phase rise (nm) |
|---|---:|---:|---:|---:|
| -0.651, inherited baseline | 112.516° | -0.000138 | -4.369748 | 1.096248 |
| 0, neutral control | 90° | -0.000238 | +0.102019 | 0.102019 |
| +0.651, reversed preference | 67.484° | -0.000305 | +4.570595 | 4.570595 |

Changes are from the thermally initialized phi=0.5 contour, not original
undeformed geometry. All cases have zero rejected steps, maximum relative mass
drift below 1.4e-14, and pass the coupled energy/dissipation acceptance check.
The neutral case preserves the broad initial central bulge without the large
near-wall ridge. Reversing the preference raises the edge instead of lowering it.
These controls establish that the ridge is driven by the chosen wall term.

The Young angles are target equilibrium values, not measured transient angles.
For example, a fit over the last 10 nm gives approximately 107.2° for the baseline
at 10 s. That measurement is sensitive to the discrete contour, finite width,
fitting window, and transient curvature; it is not a converged angle validation.

Plots and numerical summaries: `runs/wall_transport_review/wall_controls.png`
and `comparison.json`. Future run metadata records the sign convention,
equivalent Young angle, and legacy parameter provenance.

## Decision

### 2026-11-13: provenance and observation-scale check

The accessible abstract of Hooge and Netzband's *Modeling of Copper Hybrid
Bonding Anneal* (DOI 10.1109/ECTC51529.2024.00199) supports comparison with TEM,
but does not supply the 112.5 degree measurement. No source figure/table for
that value was located in the repository or accessible material during this
audit. Thus the legacy code comment remains the available provenance; do not
upgrade it to independently verified experimental data.

Added `new/measure_wetting.py` to measure apparent angles from saved contours
over 10, 20 and 40 nm windows. A manufactured straight interface recovers its
known Young angle within 1e-10 degrees for all windows. At 100 s in the corrected
coupled run, the measured angles are 109.00, 107.03 and 103.08 degrees respectively,
versus the prescribed 112.516 degrees. Finite-window contour fits are therefore
not interchangeable with a local equilibrium angle. The dense contour samples
are interpolated from the mesh; their count is not independent spatial resolution.
Do not recalibrate the wall energy against one fitting window.

Outputs: `runs/wetting_audit_20261113/angles_100s.csv` and `apparent_angles.png`.
No solver parameter changed or new anneal run was required. Next: compare an
actual TEM profile at a matched spatial scale and identify whether its reported
angle is transient/apparent or an equilibrium input.

Do not reverse the sign or set the wall energy to zero just to obtain a central
maximum. The intended Ta/TaN liner is confirmed; retain the inherited baseline
while checking supporting wetting data and apparent-angle sensitivity. Treat
the neutral and reversed wall cases as diagnostic controls. The center numerical artifact
is substantially corrected; the absolute groove/ridge prediction remains an
unvalidated interface-model result. Long anneals and new parameter sweeps should
not be presented as experimental predictions while this distinction is unresolved.
