# Mobility and wall-energy study

All cases use the same thermal initialization, temperature, mesh, coupling and numerical controls. Only the named physical parameter changes.

| Case | Maximum contour rise (nm) | Maximum contour drop (nm) | RMS difference from baseline (nm) |
|---|---:|---:|---:|
| baseline | 0.88304 | -3.62 | 0 |
| mobility_half | 0.70746 | -3.0113 | 0.17671 |
| mobility_double | 1.1225 | -4.3293 | 0.23399 |
| wall_weak | 0.28278 | -1.3269 | 0.39324 |
| wall_strong | 1.4982 | -6.1024 | 0.40642 |

Halving mobility and doubling all times reproduces the baseline with maximum phase error 9.992e-16 and contour error 5.551e-14 nm. This verifies that the mobility multiplier changes the model clock under the specified assumptions.

Parameter brackets are sensitivity hypotheses, not measured confidence intervals. Rate-rescaling is a numerical property of this isothermal, rate-independent local-history model; not physical validation.

Contours are phi=0.5 in phase coordinates. They are not reference graphs or contact surfaces. Conservation, energy/dissipation and controlled-input gates passed. No contact, bond closure, temperature-dependent CTE or plastic-history transport validation is implied.
