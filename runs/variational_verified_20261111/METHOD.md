# Energy-derived mechanics/phase coupling

## Completed milestone, 2026-11-11

`run_variational_demo.py` now advances the phase field using the derivative of
re-equilibrated FEA elastic energy, with geometry updates feeding back into FEA.
This is a separate, explicitly restricted benchmark. `run_model.py` and the
calibrated sampled-energy prescription remain unchanged.

The earlier energy audit identified the inherited phase potential as
`E_phase(phi; W) = E_interface+wall(phi) - b integral(h(phi) W r dA)`,
where `h=10 phi^3-15 phi^4+6 phi^5` and `b=interface_width/gamma` in SI units.
Its derivative matches the implemented weak form, including the wall term,
but that frozen-W potential is not the positive FEA elastic energy. The relation
between chemical potential and free-energy variation is also described in the
[official DOLFINx Cahn–Hilliard demo](https://docs.fenicsproject.org/dolfinx/main/python/demos/demo_cahn-hilliard.html).
Our sign and normalization checks use the repository's actual residual.

## Derivative chain

The existing column-mass projection is `dh = M_r^-1 B dphi`. The cell-fraction
Jacobian `J = df/dh` is integrated exactly along the graph inside each affine
triangle, including the axisymmetric radial weight. For a retained cohort
mixture at frozen intrinsic histories, the per-fraction energy derivative is
its intrinsic elastic energy density minus displaced residual-void energy.
The total-energy gradient passes back as

```
g_phase = B^T M_r^-T J^T g_fraction
```

This is a nodal energy derivative, not sampled energy or a chemical-potential
field. A consistent axisymmetric phase mass-matrix solve yields the field:

```
M_phase mu_mech = g_phase / S
S = 2*pi*L0^3*gamma/interface_width
```

Therefore `integral(mu_mech dphi r dA) = g_phase dot dphi / S`.
The benchmark's chemical-potential equation adds `mu_mech` to the existing
interface/wall variation and disables the old sampled-W term. Its acceptance
energy is `S*E_interface+wall + E_FEA_elastic`. Mechanics is re-equilibrated after
each trial phase step; both phase and the new force commit only if the trial
satisfies geometry, mass and nonincreasing benchmark-energy checks.

## Verification

- Geometry Jacobian finite differences: absolute error about 1.15e-11 at the
  smallest tested perturbation. Transpose virtual-work error about 3.5e-17.
- Complete phase-to-equilibrated-FEA derivative: relative errors decrease from
  2.89e-4 to 2.60e-5 to 2.89e-6 as perturbations shrink. This tests all maps and
  the equilibrium response together, with fixed material histories.
- Consistent chemical-potential projection preserves virtual work.
- A mass-conserving force-driven phase perturbation reduces re-equilibrated
  mechanical energy. This individual test is optimization, not annealing time.
- Actual phase evolution: four accepted steps through 0.001 s on mechanics
  8-by-8 per main layer and phase 20-by-44. Total benchmark energy decreases at
  every step, from 6.004573045878367e-13 to 6.004430222314736e-13 J. Final mass
  drift is 5.89e-15. The saved run took approximately 2.65 s after compilation.
- A failure injected after a trial FEA solve produces one rejection; retry
  matches an uninterrupted eight-step run in phase, force and energy history.
- The original phase residual/Jacobian regression against the archive passes.

Reports are in `new/verification_results/{geometry_energy_gradient,
variational_transfer,variational_retry}.json`. Saved run and plots:
`runs/variational_verified_20261111`.

## Explicit limits

The initial native thermal solve includes plasticity. During this benchmark's
phase evolution, reference offsets, plastic strains, hardening and local cohort
ratios are fixed. An unreachable yield stress enforces elastic continuation;
exact history equality is checked after each FEA solve. The stored hardening
energy convention used by other diagnostics is not included here. No transported
hardening, birth work, further plastic flow, heat equation, contact or bond
formation is claimed. The 22 C thermal reference remains unverified.

The geometry map is the existing frozen column coordinate convention. Entering
initially empty cells is rejected (apart from the existing 1e-12 fraction
roundoff tolerance). A graph coincident with a cell edge has a one-sided,
not uniquely specified two-sided derivative, so the analytic map rejects it.
The benchmark therefore starts from a manufactured surface approximately
0.94–1.15 nm above the original reference Cu top. This is not the original
calibration geometry and is not a prediction for the full anneal.

The small meshes are verification meshes, not converged resolution. Phase
bounds are reported but not constrained. Energy-based acceptance provides a
checked local sequence, not an unconditional stability theorem for arbitrary
steps or a proof of physical Cu transport.

## Next gates

Handle cell-edge crossings and birth/removal with an explicit directional or
regularized geometry/transport law, validate its energy derivative, then include
plastic evolution and its work accounting. Promote neither the birth rules nor
the force into the calibrated default until those gates are tested. The present
benchmark establishes a working variational elastic core rather than selecting
an unverified full transport law by calibration.
