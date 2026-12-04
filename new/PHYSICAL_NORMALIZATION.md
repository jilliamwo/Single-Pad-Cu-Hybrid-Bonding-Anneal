# Physical phase/FEA energy normalization

## Finding and correction

The production dimensionless phase functional uses

Ebar = integral (3/sqrt(2))*[phi²(1-phi)² + e²|grad phi|²/2] r dr dz
       - (e/2)*(Delta_gamma/gamma)*integral h_wall(phi) r ds,

where e=epsilon/L0 and h_wall=3phi²-2phi³. Its equilibrium planar profile
q(z)=0.5*[1-tanh(z/(sqrt(2)*e))] has interfacial excess e/2, not e.
The correct axisymmetric physical conversion is therefore

S = 2*pi*L0³*(2*gamma/epsilon),  E_phase = S*Ebar.

This gives gamma=1.7 J/m² and a wall free-energy jump -Delta_gamma. The previous
conversion omitted the factor two, giving gamma_eff=0.85 J/m² and half the wall
jump. Because both were halved, their ratio was unchanged, but their balance
against physical FEA elastic/hardening energies was inconsistent with the
advertised inputs. The correction does not fit or change material parameters.

The consistent mass projection of the mechanical energy gradient uses g/S.
Doubling S therefore halves the dimensionless mechanical chemical potential
at the same mechanical/phase state. Stored phase energy is doubled for energy
acceptance; FEA energy and plastic dissipation are unchanged.

## Why the time coefficient is NOT doubled

For the existing mobility m(phi)=16phi²(1-phi)²,

integral m(q) dz = 8e/(3*sqrt(2)).

The normalized Gibbs–Thomson chemical potential is e*kappa/2. Combining this
with the existing phase rate R gives the dimensional small-slope coefficient

B = R*L0⁴*[8e/(3*sqrt(2))]*(e/2)
  = factor*Ds*delta*gamma*Omega/(kB*T).

This is the intended surface-diffusion coefficient under the existing effective
surface density assumption n_s=delta/Omega. Thus the legacy rate R already gives
the intended pure-capillary clock. Changing R by another factor two would add a
new error. With the corrected S, the integrated physical mobility and physical
surface energy now have the intended individual interpretations as well.

A small-slope surface perturbation follows A(t)=A(0)*exp[-B*k^4*t]. Reference:
[Kalantarova and Novick-Cohen, Self-Similar Grooving Solutions to the Mullins
Equation](https://arxiv.org/abs/1906.06859). This benchmark does not establish the
experimental validity of the assumed Ds, delta or Omega.

## Implementation and compatibility

- new/phase_normalization.py centralizes conversion and metadata.
- run_model.py coupled defaults explicitly to physical_v1 and prints the version.
- --energy-normalization legacy_half_energy reproduces archived coupled runs.
- The low-level verification driver and preserved static one-way path retain
  their legacy defaults. The static path rejects an unsupported physical_v1 flag.
- Existing study manifests now explicitly select legacy_half_energy, preserving
  their historical interpretation. New physical_baseline.json and physical_100s.json
  select physical_v1. Do not mix versions in parameter comparisons.
- The phase residual, wall-to-surface energy ratio and kinetic coefficient are
  unchanged. A Cartesian option was added solely for the isolated relaxation test;
  axisymmetry remains the default.
- Initial force snapshots and normalization.json make the applied scale reviewable.

## Verification gates

1. Independent profile quadrature: physical planar energy 1.7 J/m²; wall jump
   equals -Delta_gamma; integrated mobility matches the analytic integral.
2. Kinetic normalization: independent physical B agrees for three temperatures
   and three interface widths, without changing R.
3. Compatibility: no-mechanical-force phase trajectories agree; initial mechanical
   force halves; explicit legacy mode reproduces the saved original benchmark.
4. Numerical relaxation: production phase residual, Cartesian 60x80 cell strip,
   sinusoidal height amplitude 0.5 nm, wavelength 250 nm, epsilon=5 nm, dt=2.5 s.
   Expected decay rate 0.00194656/s; measured 0.00203590/s, error 4.59%. This passes
   the predefined 10% finite-width/discretization gate. Mass drift <7e-15.
   This is not a full sharp-interface or mesh-convergence study.
5. Corrected coupled 10 s run: 37 accepted updates, zero rejections, mass drift
   <6e-15 and incremental-energy acceptance. Relative to legacy, contour change
   differs by 0.00661 nm RMS / 0.01921 nm maximum; rise changes 0.883 to 0.899 nm.

## Interpretation and next step

The energy-normalization inconsistency is resolved for the experimental coupled
pipeline. The small short-time profile change does not make the correction
optional; it fixes the meaning and balance of physical parameters.

The outer-radius ridge persists, so this correction alone does not explain it
away. Long-time morphology, wall-driven redistribution, physical plastic-history
transport, experimental kinetics and contact remain separate questions. Continue
with a corrected staged-duration trajectory and compare like-for-like observables,
without retuning the model to force a central maximum.


The corrected 100 s case also completed: 217 accepted steps, no rejections,
83.6 wall seconds, conserved mass and energy/dissipation gates. Contour evolution
versus the legacy surface-focused case differs by 0.01818 nm RMS / 0.03562 nm
maximum. The legacy contour was reconstructed from saved P1 connectivity;
that extraction agrees with a new-run FEniCS contour CSV to 4e-10 nm.
