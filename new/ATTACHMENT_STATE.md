# Attachment reference state: constitutive decision and implementation boundary

## Finding from the existing code

The Cu elastic strain is eps(u)-thermal-eps_p. Newly occupied Cu currently gets
zero plastic strain and accumulated strain under virgin_at_reference, but still
uses the ORIGINAL reference coordinates and thermal reference temperature.
Consequently, virgin means no prior plastic history; it does not mean zero stress
at the current annealing temperature and displacement. This is an existing model
assumption, not a newly discovered violation of the J2 return mapping.

Surface-growth research explicitly treats the state of attached material as
additional kinematic information. Naghibzadeh, Walkington and Dayal introduce
elastic deformation for added material in an Eulerian surface-growth framework:
https://arxiv.org/abs/2111.09903
Bergel and Papadopoulos describe evolving reference configurations and the
stress/deformation consequences of material attachment:
https://link.springer.com/article/10.1007/s00466-021-02044-y
These works motivate distinguishing attachment state from plastic history;
they do not determine the correct state for Cu surface diffusion in this model.

## Small-strain candidate, not yet enabled

For an explicit attachment-reference offset A, use

    eps_e = eps(u) - eps_thermal(T) - eps_p - A.

If one CHOOSES zero elastic stress for newly attached material at a prescribed
birth strain eps_b and temperature T_b, then

    A_new = eps_b - eps_thermal(T_b) - eps_p_new.

A is a separate symmetric tensor, potentially with nonzero trace. It must not be
stored in the traceless J2 plastic-strain field or counted as equivalent plastic
strain. Holding A fixed thereafter gives the normal elastic response to later
strain and thermal increments. Zero stress at attachment is a hypothetical
closure to test, not an experimentally justified Cu deposition law. Local
zero trial stress also does not guarantee zero stress after global equilibration.
Neither a lattice velocity nor a general finite-deformation reference map is
provided by this small-strain algebra.

## Why averaging history also affects energy

At one prescribed strain with common linear elasticity C, two material groups
with fractions a,b and elastic strains e_a,e_b have stored energy

    W_groups = a/2 * e_a:C:e_a + b/2 * e_b:C:e_b.

Replacing them by a single averaged strain e_bar=(a*e_a+b*e_b)/(a+b) preserves
mean stress, but loses

    W_groups - (a+b)/2 * e_bar:C:e_bar
       = a*b/[2*(a+b)] * (e_a-e_b):C:(e_a-e_b).

This nonnegative variance term is an algebraic consequence, not a physical
recovery law. Our one-history-per-integration-point mixture does not retain that
within-cell distribution. J2 yielding is nonlinear, so averaging also need not
preserve future plastic response. An attachment offset alone does not solve this
mixture issue, and a conserved history scalar alone would not solve it either.

## Verification completed

`python new/validate_attachment_state.py` runs independent prescribed-strain
identities with Cu constants, no FEA or phase solve. The illustrative example
has zero new plastic strain but original-reference trial stresses about71–90 MPa.
Choosing a separate birth offset makes that initial elastic trial stress zero;
the offset has nonzero trace0.0006. Subsequent imposed strain responds elastically.
Two-group stored energy differs from averaged-history energy by4.332 J/m^3,
while their mean stresses agree. These numbers are manufactured examples, NOT
stresses, energy errors, or predictions measured in the hybrid-bonding run.

## Concrete next implementation requirements

1. Keep attachment-reference state distinct from plastic strain/hardening state,
   including snapshot, rollback, restart compatibility, and output metadata.
2. Start with a material-point benchmark retaining separate old/new material
   groups, so weighted stress AND stored energy can be verified independently.
3. Compare original-reference and explicit attachment-state closures on the SAME
   prescribed strain/temperature path. State the target attachment stress and
   treatment of reference temperature; do not infer them from phase conservation.
4. Only then consider an optional equilibrium-coupled implementation with a
   documented approximation for merging material groups and corresponding energy.
   Update the phase energy coupling consistently before claiming thermodynamic
   consistency. Preserve the calibrated original-reference path as baseline.

Current decision: production and pilot mechanics are unchanged. Do not promote
stress-free attachment to the default without physical justification. The next
work is an isolated state/constitutive prototype, not another long annealing run.

## Isolated cohort prototype implemented

`attachment_point.py` implements a prescribed-strain small-strain material point
with separate groups (cohorts) of Cu. Each group stores its fraction, symmetric
reference offset, traceless plastic strain and accumulated equivalent plastic
strain. Groups share an imposed total strain and temperature but retain their own
reference states and J2 updates. Stress and elastic energy are summed with each
group's fraction exactly once. There is no averaging or merging of histories.
The unoccupied fraction contributes no stress in this prototype; the production
residual-void stiffness is not part of this isolated point model.

Attachment explicitly selects `original` or `stress_free_at_attachment`.
The latter defines a zero-elastic-trial-stress offset at the supplied birth strain
and temperature. The offset stays fixed during later strain/temperature loading.
This does not imply zero stress after global equilibrium or justify that physical
choice for Cu. Newly added groups start with zero plastic history in both cases.

`trial` returns a new candidate state and diagnostics without modifying its input.
Group arrays are copied and marked read-only. A failed or discarded trial leaves
the original state intact. Removal requires explicit retained fractions for each
group: the model does not invent which material is removed, transport history
between points, or compress distinct groups into an averaged state.

Verification command (numpy only):

```sh
python new/validate_attachment_point.py
```

Checks cover zero trial stress on attachment, separately weighted stress/energy,
thermal response, the single-group analytic J2 radial return, plastic loading,
unloading and reloading, hardening monotonicity, yield consistency, tracelessness,
input immutability, explicit removal and overfill rejection. Results are saved in
new/verification_results/attachment_point.json. Stored elastic energy excludes
plastic dissipation and hardening free energy; this is not a total-energy balance.

The prototype is NOT imported by the FEA or phase solvers. It has no equilibrium
solve, spatial transport, phase coupling, or production restart format. Cohort
count grows if material is repeatedly attached; a future bounded representation
would need verified approximation/error accounting rather than silent averaging.
Next implementation gate is a small equilibrium-coupled benchmark preserving
separate group stresses and energy before any full anneal integration. Existing
baseline simulations and constitutive defaults remain unchanged.

## Scalar equilibrium benchmark completed

`validate_attachment_equilibrium.py` couples the cohort model to force equilibrium
for one homogeneous affine axial element. Both lateral strains are constrained
to zero; their stresses are reactions. The axial strain is the unknown, and the
target force divided by the full reference cross-section equals the weighted
cohort axial stress. This is a scalar equilibrium benchmark, not a spatial FEniCS
assembly or a traction-free-lateral uniaxial test.

A0.6 occupied fraction first equilibrates under8 MPa full-section axial stress.
Adding0.2 material with the original reference state reduces axial strain to75%
of its previous value in the elastic test. Adding that fraction stress-free at
the existing strain leaves equilibrium unchanged at birth. Subsequent loading
uses the combined0.8-fraction stiffness. Thermal increments agree with the
analytic laterally constrained response. A finite-difference derivative of
stored elastic energy agrees with the axial force density on the elastic branch.

The benchmark also exercises plastic loading, unloading and reverse loading.
All residual evaluations start from the same accepted histories. Only a converged
root's candidate can be accepted, and an unbracketed force solve leaves the input
history unchanged. Yield consistency, traceless plastic strain, and monotonic
accumulated strain are checked for each cohort.

```sh
python new/validate_attachment_equilibrium.py
```

Requires numpy/scipy. Report: new/verification_results/attachment_equilibrium.json.
No production solver, original calibration, phase energy coupling, default
attachment rule, or saved simulation has changed. The benchmark is under imposed
force and kinematic constraints; it is not an annealing prediction or proof of
the physical validity of stress-free attachment. Next gate is a spatial FE patch
comparison retaining distinct cohort histories/energies before any integration
into the full two-way pilot.

## Spatial FEniCS cohort milestone (2026-11-04)

`cohort_plasticity.py` now assembles the axisymmetric displacement equilibrium
with independent degree-4 quadrature reference offsets, plastic strains, and
hardening variables for each Cu cohort. Each has a DG0 volume fraction. Stress
and stored elastic energy are summed with those fractions; histories are never
averaged. Dielectric and residual-void contributions retain their existing laws.
The original solver is used unless the explicit `cohorts` argument is supplied.
Cohort results expose `result.cohorts`; `result.plastic_state` is None, because a
single averaged history would not represent this state.

`cohort_mechanics.py` connects this solver to the existing column-mass geometry
transfer and staggered phase feedback. Every trial copies accepted histories.
Only successful coupled steps commit the new displacement, geometry and cohorts.
Local material loss removes all local cohorts proportionally, preserving the
surviving intrinsic histories. Gained material forms a separate virgin cohort:

- `original`: zero reference offset, original thermal reference retained.
- `stress_free_at_attachment`: offset equals the previous total strain minus
  thermal strain, giving zero elastic strain before the next equilibrium solve.
  After equilibration, the new material can carry stress.

These are explicit experimental attachment/removal assumptions, not derived
material transport. Birth in formerly empty cells uses the residual-void
extension of the previous displacement; that extension is not a measured
attachment configuration. Temperature is fixed during cohort continuation.
There is no plastic-history advection, creep, contact, or completed thermodynamic
free-energy/dissipation closure. The 22 C reference remains unverified.

A maximum of eight cohorts is allowed by the demo. Each growth update may add
one cohort. Exceeding the cap rejects the proposal before solving, with accepted
state intact. There is no automatic merging, restart support, or long-anneal
scalability claim. Exported fields are visualization outputs, not restart files.

Validation in `verification_results/cohort_mechanics.json` covers native spatial
J2 agreement, identical-cohort splitting, distinct attachment responses,
stress-free birth, independent history retention during loss, failed-equilibrium
rollback, stale commits, the cohort cap, four actual phase/mechanics steps,
failed coupled-step retry equivalence, mass conservation and ParaView exports.
Existing fractional-mechanics and feedback-loop regression checks also pass.

The saved demo at `runs/attachment_cohort_verified_20261104` compares both birth
references over 0.1 s, dt=0.025 s, mechanics 8 by 8 per main layer and phase
20 by 44. Both cases accept four steps without rejection and finish with five
cohorts. Relative mass drift is below 2e-15. Maximum final surface difference is
3.36e-6 nm; sampled mechanical-energy relative L2 difference is 3.18e-4 (0.0318%).
These coarse short-time differences establish no physically resolved sensitivity.
Phi ranges approximately -0.00239 to 1.00664, another reason not to use this demo
as a quantitative anneal prediction. The synthetic 1.5 nm growth verification
produces a 0.00719 nm maximum displacement difference between attachment choices;
that is a manufactured mechanics test, not the phase-run result.

Next gate: establish a defensible material-transfer/birth rule and a controlled
spatial/time sensitivity test before promoting this bounded prototype. No new
production run is needed to establish the completed workflow milestone.

## Spatial transfer-energy audit

`cohort_energy.py` now records a stored-elastic-energy budget in every cohort
trial's `stored_energy_budget` diagnostics. It separates Cu energy before
transfer, energy removed with lost fractions, energy added at birth, prepared
energy at the old displacement, and energy after equilibrium. It also records
individual final cohort energies. The transfer partition must satisfy
`prepared - before + removed - added = 0`, up to assembly roundoff.

`validate_cohort_energy.py` exercises both reference choices through prescribed
surface shifts of +1.5 nm, -1 nm, and 0 nm on the small 8-by-8 mechanics mesh.
These are manufactured geometry changes, not a phase/diffusion trajectory.
All six solves satisfy the equilibrium and yield checks; the partition residual
is below 2.4e-29 J. Separate cohort energies sum to the solver's Cu energy.
Original-reference birth adds 5.61e-16 J in the first growth step, while
stress-free birth adds zero at the old displacement. Removal carries positive
stored energy out in both cases. The Cu equilibration-energy change can have
either sign; it includes redistribution with the surrounding dielectric and
must not be labelled plastic dissipation.

This audit is not a first-law balance: it excludes chemical/surface energy,
hardening energy, plastic work, transport work and thermal exchange. It exposes
what the current elastic-energy coupling computes without selecting a physical
birth rule. Report: `verification_results/cohort_energy.json`.

## Residual-void dependency audit

Cohort continuation now inherits `residual_void_E_Pa` from the initial mechanics
result and records it in each trial's diagnostics. Previously a nondefault
initial value would silently revert to the solver default during continuation.
The existing 1000 Pa demos were unaffected.

`audit_attachment_void.py` performs the same manufactured growth/removal/regrowth
cycle for both attachment references at 100, 1000 and 10000 Pa on mechanics
meshes of 8 and 12 cells per main layer/direction. It compares displacement
across the entire domain and Cu stored energy against the 1000 Pa case on the
same mesh. Each case also checks no-op continuation, equilibrium, yield and the
energy-transfer partition. Report: `verification_results/attachment_void_sensitivity.json`.

This varies only the magnitude of the existing isotropic residual-void law.
Insensitivity to that magnitude would not establish a physical birth strain:
alternative extension laws, boundary conditions, geometry resolution and
material-history transport can still change the result. The two meshes are
small diagnostic meshes, not a quantitative convergence study.

Audit result: all 12 combinations completed, including 36 geometry-cycle
updates and 12 no-op checks, in about 134 s on this machine. Against the same-mesh
1000 Pa baseline, the largest all-domain displacement difference was 7.76e-9 nm
and the largest relative Cu-energy difference was 1.45e-9. These are below the
scale resolved by the present solver settings; there is no resolved sensitivity
to void-stiffness magnitude in this narrow test. This does not prove the
extension field or stress-free birth assumption physically correct. The coupled
four-step regression, including failed-step rollback, also passes after the fix.

## Birth-strain extension sensitivity

An explicit `nearest_cu_strain` experimental attachment option now distinguishes
birth-reference uncertainty from residual-void stiffness magnitude. It copies
the nearest occupied quadrature point's total-strain-minus-thermal-strain tensor
into previously empty quadrature points, using Euclidean distance in reference
(r,z). Already occupied points retain their local reference. The new material
still starts with zero plastic strain and hardening; this does not copy donor
plastic history, transport atoms, or conserve a transported state quantity.
Equidistant donors follow the spatial tree's ordering; no mesh-independent
nearest-donor law is claimed.

Unlike `stress_free_at_attachment`, this reference generally does NOT give zero
stress in the current local displacement. Its name deliberately describes the
strain-reference source rather than claiming stress-free local attachment.
Existing defaults, calibrated mechanics, and demo cases are unchanged.

`audit_attachment_extension.py` compares both choices through the same prescribed
+1.5 nm, -1 nm, 0 nm surface cycle on 8 and 12 mechanics meshes. It checks donor
selection/source immutability, equilibrium, yield and stored-energy partition.
Report: `verification_results/attachment_extension.json`. This is an experiment
on two hypothetical birth rules, not a physical phase-transport trajectory or a
convergence claim. No new user anneal run is required.

Results: the largest componentwise displacement differences inside the initial
Cu region are 0.00163 nm (8 mesh) and 0.00112 nm (12 mesh). Across the entire
domain, including artificial void, maxima are 0.00808 and 0.00897 nm. Maximum
relative Cu-energy differences are 0.0353% and 0.0264%, respectively. The
nearest-Cu rule adds about 6.4–6.8e-16 J at first birth, versus zero for the local
stress-free rule. All 12 geometry updates passed the checks, and the existing
four-step coupled regression also passes. These differences are much larger
than the preceding stiffness-magnitude sensitivity, but two coarse meshes do
not establish quantitative convergence. The birth-reference assumption remains
a model uncertainty; stiffness insensitivity does not resolve it.

## Plastic-increment accounting (2026-11-05)

Each cohort update now records `plastic_increment_budget` alongside its elastic
transfer budget. It compares prepared and equilibrated histories at fixed cohort
fractions and reference offsets. It independently integrates final stress times
plastic-strain increment, rather than inferring plastic work from lost elastic
energy. Output is per cohort and summed in joules.

The associative J2 flow and backward-Euler return mapping are described in
[Bleyer et al.'s FEniCSx plasticity tour](https://bleyerj.github.io/comet-fenicsx/tours/nonlinear_problems/plasticity/plasticity.html).
Using those equations, our algebraic check is

```
sigma_new : Delta_ep = (Y + H*p_new)*Delta_p
```

For this diagnostic we explicitly ASSUME the quadratic hardening-energy
convention `psi_h = H*p^2/2`. The calibrated yield curve alone does not establish
what fraction of Cu plastic work is physically stored or converted into heat.
Under this convention the derived endpoint-work partition is

```
endpoint plastic work = Delta_psi_h + Y*Delta_p + H*(Delta_p)^2/2
```

The final term is endpoint-integration excess relative to the continuous
hardening-work integral. It is not additional measured physical dissipation.
Neither endpoint work nor the nonnegative remainder is applied as a heat source.
The diagnostics do not change mechanics, the phase driving energy, temperature,
or the attachment rules. Chemical/surface energy, transport work, hardening
energy carried by transferred material, and a full coupled first-law balance
remain outside this increment audit.

`validate_cohort_energy.py` now exercises all three attachment choices through
nine small spatial growth/removal/regrowth updates. It checks the identity per
cohort, nonnegative work components, actual positive plastic loading, and the
negligible-work stress-free growth case, in addition to the existing equilibrium
and elastic-transfer checks. Report: `verification_results/cohort_energy.json`.
