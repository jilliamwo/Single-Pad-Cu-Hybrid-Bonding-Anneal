# Coupled research study

This is a fixed-property sensitivity dataset, not temperature/material calibration.

| Case | T (C) | Initial center uz (nm) | Maximum contour change (nm) | Kinetic coefficient (1/s) |
|---|---:|---:|---:|---:|
| T200 | 200 | 1.72361 | 0.430817 | 0.00011164 |
| T250 | 250 | 2.54726 | 0.698933 | 0.000827952 |
| T300 | 300 | 3.62644 | 1.11562 | 0.00429278 |

Initial uz includes constraint-induced elastic and plastic response to thermal mismatch. It is not isolated free thermal expansion. Phase contour change measures subsequent morphology in the phase coordinate convention; the mass-equivalent reference graph is a different exported quantity. No sum of these outputs is asserted to be a valid deformed contact surface.

The study changes both thermal loading and Arrhenius kinetics. It does not separate their causal effects. Cu/SiO2 E, nu, alpha, yield, hardening and surface energy remain fixed; only the specified controls change. Local spatial plastic history, the assumed thermal reference, smoothing and finite mesh resolution limit physical interpretation.

Mechanical XDMF files contain displacement in metres, stress components in Pa and total stored elastic energy density in J/m³, on reference coordinates normalized by 500 nm. Phase contours are phi=0.5, with z measured from the Cu bottom. No bonding/contact event is inferred.
