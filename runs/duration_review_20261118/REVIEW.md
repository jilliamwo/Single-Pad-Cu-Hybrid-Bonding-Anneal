# Corrected 300 s duration extension

The user's `symmetric_300s_retry` completed in 198.24 s with 617 accepted steps,
zero rejections and maximum relative mass drift 1.49e-14. The saved two-way
driving-energy plus incremental plastic-dissipation inequality passes at every
step. Phase extrema were -0.0000594 and 1.000246: small overshoots, not clipping.
Configuration and mesh match the corrected 100 s baseline except duration and
output cadence. Ten shared saved times agree within 1.29e-10 nm in contour height.

| Quantity | 100 s | 300 s |
|---|---:|---:|
| Center change since thermal initialization (nm) | +0.1195 | -0.8375 |
| Center above original recessed top (nm) | 2.6610 | 1.7040 |
| Radius of maximum contour height (nm) | 183.75 | 165.00 |
| Maximum global contour height (nm) | 1000.8268 | 1001.9518 |
| Edge change since thermal initialization (nm) | -7.6896 | -10.1150 |

The center rises initially and then falls, crossing its thermal initial level
around 150 s. The ridge grows and moves inward; a central maximum is not obtained
by 300 s. Remaining above the original top does not negate the later depression.
This limits earlier statements about the center correction: it suppressed the
identified planar-interface artifact, not all possible center recession.

A new flat-interface crossed-mesh control through 300 s has center change
0.000196 nm and radial height range 0.009137 nm, with mass drift 4.67e-15. The old
0.5 nm planar pit has not returned. This does NOT establish spatial convergence
for the curved wall-driven surface or prove its physical accuracy. Late center
lowering is consistent with redistribution in the present model, but its cause
requires a matched long-duration control and its magnitude needs verification.

The fitted apparent angle at 300 s is 109.58/108.15/105.12 degrees over
10/20/40 nm windows, versus the 112.516 degree prescribed equilibrium angle.

Next: run a matched 300 s neutral-wall diagnostic, leaving the Ta/TaN baseline
unchanged. Do not advance directly to 7000 s or tune the wall energy to force a
central maximum. This distinguishes boundary-driven redistribution from effects
that persist without wall preference. Use the same mesh and numerical controls.

```
python run_model.py coupled --duration-s 300 --save-interval-s 10 --wall-energy 0 --output runs/neutral_wall_300s_control
```

This is a diagnostic alternative, not a replacement physical assumption.
