# Phase mesh review and project progress

The model is a working research prototype: native J2 mechanics, two-way phase
coupling, isothermal holds, visual playback and diagnostic archives operate.
Quantitative evolving-surface accuracy and physical transport remain open;
thermal ramps, creep, contact and bond formation are not implemented.

The old 20x44 phase mesh produces strongly mesh-sensitive oscillations. Changing
to uniform 30x66 changes the final 100 s graph by 2.644 nm RMS, exceeding the
previously reported 0.381 nm feedback effect. Those old feedback numbers must
not be interpreted as spatially resolved physical effects.

Concentrating 40 of the 66 phase rows in z=450–550 nm greatly reduces phase
overshoot and surface oscillations without changing mechanics resolution.
Surface layouts with 30 and 40 radial cells differ by 0.0998 nm RMS and 0.3664 nm
maximum. These are mass-equivalent reference graph differences, not deformed
surface displacements. Radial agreement alone is not full convergence.

All three new 100 s runs completed with 217 updates and no rejected steps.
Mass drift was below 1e-14 and energy/dissipation acceptance passed throughout.
They took approximately 87–99 seconds with 3,960 or 5,280 phase triangles.
The mechanics mesh stayed at 8 radial cells and 8 per main layer.

Use the surface-focused layout for subsequent exploration, then repeat the
feedback controls there. No long fine-mesh production run is required now.
