# Energy-derived mechanics/phase coupling

Normalization update: new/PHYSICAL_NORMALIZATION.md supersedes the old physical
energy scale described below. `physical_v1` uses twice that phase-energy scale
and half the dimensionless mechanical force; legacy runs remain reproducible.

Current extension: regularized occupancy and evolving J2 plasticity are implemented
and verified in the final section below. Earlier sections document the frozen
elastic benchmark retained for comparison.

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


## Regularized plastic two-way milestone (2026-11-11)

The optional `run_variational_demo.py --regularized --plastic` now starts from
the original nominal Cu graph and supports cell-edge crossings and occupancy
in initially empty cells. A conservative C1 occupancy integral uses a specified
smoothing half-width (0.2 nm by default); it preserves graph volume without
refining the mechanics mesh. This changes the subcell representation, so it is
not identical to the sharp calibration geometry.

J2 histories now evolve during phase steps. The mechanical derivative comes
from the re-equilibrated incremental potential
`elastic energy + integral(f * (H*p_new^2/2 + Y*(p_new-p_old)))`.
Here f is occupancy, H is the isotropic hardening modulus and Y the initial
yield stress. The quadratic stored-hardening and Y*Delta_p dissipation split
is an explicit modeling convention. Transpose geometry/column maps and a
consistent phase mass solve transfer this derivative to chemical potential.
Before the next step, the derivative is recomputed relative to the newly
accepted histories. Rejected proposals do not commit any history.

Four updates through 0.001 s completed in about seven seconds using mechanics
8x8 per main layer and phase 20x44. Each update satisfied new stored energy
plus plastic dissipation <= prior stored energy. Maximum phase mass drift was
2.01e-15; the original Cu yield violation was below 1 Pa. The full incremental
energy derivative matched finite differences to 4.04e-7 relative error.
Injected-failure recovery matched an uninterrupted smaller-step run.
Results: `runs/regularized_plastic_verified_20261111`.

Widths 0.1/0.2/0.4 nm produced similar short-run phase fields, but mechanical
chemical-potential vectors differed by approximately 10.4% and 12.7% from the
0.2 nm case. This is a sensitivity result, not convergence or calibration.
See `runs/regularized_plastic_width_study_20261111`.

The remaining major physical closure is history transport: histories stay in
spatial cells, persist after removal, and are reused on regrowth; initially
empty cells start virgin. They do not advect with diffusing Cu. This is an
explicit mathematical benchmark, not a validated transport/birth law. Frozen
elastic comparison cases exceeded the original Cu yield surface by roughly
300 MPa, which is why evolving plasticity matters here. No heat PDE, creep,
contact or bond formation has been added. The 22 C reference is still unverified.

Next: test and select physically justified transport of plastic strain and
stored energy, then establish width/time/mesh sensitivity before promotion to
long anneals. The calibrated default remains unchanged. No production run is
needed from the user for this milestone.


## Runnable extended workflow

`run_model.py coupled` enables the regularized plastic model with configurable
hold duration, step growth, visual export intervals and diagnostic recovery.
The benchmark's old physical-top mesh ceiling prevented motion above the
1000 nm dielectric top. Optional `ReferenceGeometry.headroom_nm` now separates
`mesh_top` from physical `top`; the dielectric mask terminates at physical top,
and added rows contain residual-stiffness void until occupied by Cu. Existing
geometry defaults have zero headroom; the coupled runner adds 50 nm in four
rows. The full derivative check passes with this extension (~4e-7 relative).

Both 100 s runs (maximum steps 1 s and 0.5 s) complete with energy/dissipation
checks and mass conservation. Their final reference graphs differ by 0.0545 nm
RMS / 0.1322 nm maximum. This is a pairwise time sensitivity result on the small
mesh, not spatial convergence. Phase extrema around -0.019 and 1.018 are
reported rather than clipped in the solver. The browser color map clips only
its display. Local history, smoothing and other physical scope limits above
still apply; no contact event or bonded area is inferred from surface motion.


## Driving controls

The optional `driving_mode` isolates force feedback while preserving initial
thermal geometry, phase kinetics, material history convention and passive FEA.
Let g0 be the initial energy gradient with respect to phase degrees of freedom.
For `frozen`, the phase driving potential is
`E_phase(phi) + E_mech_initial + g0 dot (phi - phi_initial)`.
For `none`, it is `E_phase(phi) + E_mech_initial`. Their mechanical solves still
advance diagnostic local plastic histories, but do not affect the applied force
or phase acceptance. `acceptance_potential_J` records the potential used;
`total_benchmark_energy_J` remains actual phase plus FEA stored energy, and
plastic dissipation remains separately recorded. Only two-way acceptance adds
that dissipation to the candidate stored energy. No default equations change.
