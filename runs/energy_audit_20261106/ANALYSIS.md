# Coupled energy audit review

The implemented phase chemical potential is the variation of a frozen-W
potential with a **negative** mechanical term, -b h(phi) W. The independent
finite-difference test verifies bulk, gradient, wall and mechanical signs against
the actual residual. This is not the positive stored elastic energy of the FEA.
It must not be added to the FEA energy or plastic work as a total-energy balance.

The audit separates phase evolution with fixed W, diffusive dissipation,
finite-step energy defect, and the change caused by refreshing W after mechanics.
The partition residual checks bookkeeping; it is not a separate conservation law.
No unconditional energy-stability theorem is assumed for the time integrator.

| Case | dt (s) | Phase defect sum (normalized) | W-refresh change (normalized) | Endpoint plastic work (J) |
|---|---:|---:|---:|---:|
| frozen | 0.025 | -2.34558e-07 | 0 | 0 |
| frozen | 0.0125 | -1.34767e-07 | 0 | 0 |
| stress_free_at_attachment | 0.025 | -2.34397e-07 | 3.63807e-09 | 1.04999e-17 |
| stress_free_at_attachment | 0.0125 | -1.34671e-07 | 3.86728e-09 | 1.11623e-17 |
| nearest_cu_strain | 0.025 | -2.34397e-07 | 5.51226e-09 | 4.00595e-18 |
| nearest_cu_strain | 0.0125 | -1.34671e-07 | 4.44042e-09 | 6.14041e-18 |

Six cases completed on mechanics 8-by-8 per main layer and phase 20-by-44,
through 0.05 s. The two timestep settings also change mechanics update cadence;
this is a combined temporal sensitivity check, not an isolated phase-order study.
These coarse results are not quantitative anneal predictions or proof of a
physical attachment law. The positive dissipation term does not by itself prove
that the full coupled model dissipates a common physical free energy.

## What this establishes

- Phase energy accounting now runs end to end alongside elastic transfer and
  plastic-work accounting, for both birth-reference hypotheses.
- Accepted steps alone appear in the phase audit; retry equivalence is tested.
- The current W-based forcing is an inherited driving prescription. A common
  total-energy derivative through geometry transfer and history evolution has
  not been established. Do not fix this by simply reversing its sign or adding
  plastic work to W.

The next implementation should derive the mechanical phase force from an
explicit transport/reference-state rule and test its directional derivative
against total energy. Existing calibrated results remain the reference comparison.

View energy_audit.png for the normalized phase budgets. Each case also contains
phi.xdmf and mechanical_energy.xdmf, with their H5 companions, for ParaView.
