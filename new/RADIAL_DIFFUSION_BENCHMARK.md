# Independent check of late center lowering

## 2026-11-23: nonlinear curvature extension

`nonlinear_radial_diffusion.py` now implements the full graph geometry:

```
kappa = (1/r) d/dr [r h_r / sqrt(1+h_r^2)]
h_t = -(B/r) d/dr [r kappa_r / sqrt(1+h_r^2)]
h_r(R)/sqrt(1+h_r(R)^2) = Delta_gamma/gamma
outer curvature flux = 0; regular axis
```

The surface metric is retained in both curvature and diffusion. Annular finite
volumes preserve the weighted volume. The discrete energy includes surface area
and wall work; its gradient is exactly -w*kappa and its derivative along the
semi-discrete flow equals negative nonnegative diffusion dissipation. SciPy BDF
integrates the resulting stiff system with a five-diagonal Jacobian sparsity
pattern. This is a separate reference, not a silent change to the phase equations.

`validate_nonlinear_radial.py` passes: energy directional derivative, energy-rate
identity, stationary constant-curvature cap, flat neutral interface, analytical
small-amplitude radial-mode decay, 100/200 radial-cell agreement through 7000 s,
and tighter ODE tolerance. Maximum 100/200-cell profile RMS discrepancy is
0.001364 nm; tighter integration changes heights by at most 1.26e-6 nm. The
analytical radial-mode amplitude error is 4.94e-6 relative. No FEA mesh refinement
is involved. The reference has no FEA feedback, creep, opposing pad or contact.

The 7000 s nonlinear reference predicts a sampled minimum near 540 s,
near-axis recovery of the thermal initial height near 1040 s, and a near-axis
maximum near 3370 s. At 7000 s its near-axis height change is +18.704 nm relative
to thermal initialization. These timings depend on the inherited diffusivity
and wall energy and have 10 s output resolution. They are not validated
experimental annealing times. Output: `runs/nonlinear_reference_7000s_20261123`.

Against the coupled 300 s contour, nonlinear geometry reduces profile RMS
disagreement from 0.233 to 0.129 nm. Remaining differences include finite-width
phase physics, different spatial discretizations, and mechanical coupling.

The independent model can be run in the scientific Python environment:

```
python new/nonlinear_radial_diffusion.py runs/symmetric_300s_retry --duration-s 7000 --output runs/nonlinear_reference_local
```

The original small-slope analysis below is retained as development history.

## Matched 300 s wall control

The user's neutral-wall control completed with 617 accepted steps, no rejections,
and maximum relative mass drift 1.80e-14. Its center change is -0.02749 nm,
compared with -0.83753 nm in the inherited Ta/TaN baseline. Edge changes are
+0.07491 and -10.11495 nm respectively. Thus changing only wall preference
changes center evolution by approximately 0.810 nm. The initial phase contours,
physical/numerical settings other than wall energy, and accepted time grids
match. Both saved energy histories pass their driving-energy checks.

The neutral profile is nearly a broad central bulge, but its maximum is at
r=71.25 nm, only 0.01870 nm above its axis height. Do not claim exact central
maximality or experimental validation. See `runs/wall_300s_review_20261118`.

## Independent governing equation

Added `benchmark_radial_surface_diffusion.py`, using a sharp surface height h(r,t),
not a diffuse phase field:

```
h_t = -B L_r(L_r h),   L_r h = (1/r) d/dr(r dh/dr)
h_r(R) = s,           (L_r h)_r(R) = 0
axis: regularity and zero radial flux
s = (Delta_gamma/gamma) / sqrt(1-(Delta_gamma/gamma)^2)
B = factor * Ds * delta * gamma * Omega / (kB*T)
```

This is the axisymmetric small-slope surface-diffusion equation. The classical
planar form and importance of boundary conditions are discussed in
[Kalantarova and Novick-Cohen](https://arxiv.org/abs/1906.06859). The radial
operator here is derived from cylindrical divergence, not taken as a numerical
result from that paper. The benchmark shares the phase model's assumed physical
diffusivity, wall preference, and initial contour; no parameters are fitted.
For this case B=4878.751 nm^4/s and s=-0.41454.

Annular finite volumes conserve integral(r*h dr). A weighted symmetric radial
Laplacian is diagonalized and its fourth-order linear evolution is integrated
with a matrix exponential. The wall slope enters the first Laplacian as a
boundary source; the outer diffusion flux is zero in the second Laplacian.
This requires no FEA solve, plasticity, phase-field thickness, or phase mesh.

## Verification and comparison

- Flat neutral interface stays flat within 1e-12 nm.
- Analytical radial mode J0(k*r), with J1(k*R)=0, decays as exp(-B*k^4*t).
  At 300 s, measured/expected amplitude ratios are 0.92241235/0.92240779;
  relative error is 4.94e-6 (gate: 1e-3).
- Increasing the inexpensive radial reference grid from 100 to 200 cells changes
  the final negative-wall profile by 0.00103 nm RMS (gate: 0.02 nm).
- Maximum conserved mean-height error is below 9e-14 nm.
- At 300 s, the reference predicts about -0.866 nm innermost-cell lowering and
  a peak at r=166.875 nm. The coupled phase field gives -0.838 nm at the axis
  and a peak at r=165 nm. At the reference cell center r=0.625 nm, the phase
  change is -0.842 nm. Full-profile RMS difference is 0.233 nm.
- The neutral reference predicts +0.040 nm near-center change versus about
  -0.027 nm in the coupled phase field; its full-profile RMS difference is
  0.099 nm. Thus the agreement is not exact and does not establish precision
  below a tenth of a nanometre for all observables.

Outputs: `runs/radial_diffusion_verified_20261118` and
`runs/radial_neutral_benchmark_20261118`. Each reference calculation takes
approximately one second; no production FEA mesh was refined.

## Interpretation and next milestone

The late center depression is reproducible with an independent capillary
surface-diffusion formulation under the same wall assumption. Fourth-order
surface relaxation does not require every point to rise monotonically: an edge
groove, adjacent ridge and transient interior depression can coexist with
conserved volume and decreasing energy. This supports a boundary-driven
redistribution mechanism rather than attributing the whole signal to the known
flat-interface defect.

This is numerical/formulation verification, not validation of the Ta/TaN wall
energy or measured hybrid-bonding behavior. The reference linearizes slopes,
whereas |s|=0.415 is only moderately small; it omits mechanical feedback. The
phase model's local plastic history and coarse application mesh remain limits.
Retain the physical baseline. Next compare the nonlinear sharp-interface
curvature/mobility response or a matched experimental surface profile; do not
set wall energy to zero merely to force the desired morphology. A long anneal
may now be explored as a provisional scenario, but not as an experimentally
validated bonding prediction.
