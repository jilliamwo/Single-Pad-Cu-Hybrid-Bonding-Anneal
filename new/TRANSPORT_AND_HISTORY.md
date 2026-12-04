# Diffusion transport and plastic history: model decision

## What the implemented equations supply

The first weak equation in phase_field_solver.py is

    integral (phi_new - phi_old)*q*r dA
      - dt * integral J dot grad(q)*r dA = 0,
    J = -kinetic_rate * 16*phi_old^2*(1-phi_old)^2 * grad(mu_new).

Thus phi evolves by conserved diffusion in axisymmetric coordinates. The mobility
is lagged at the old phase state. J is phase-content flux in normalized coordinates
per second, not automatically the velocity of the solid lattice. In physical
length units the corresponding flux has a factor L0; chemical potential here is
the normalized mixed unknown defined by the existing residual.

The mechanical problem is small-strain quasistatic equilibrium with local J2
plastic loading. It has no lattice-transport velocity, dislocation-density field,
recovery law, or material reference-map evolution. The frozen vertical coordinate
shift used in coupling is a transfer convention, not a material trajectory.

## What does not follow from conservation

A conserved integral of phi does not determine the evolution of the plastic
strain tensor or scalar hardening state. One could postulate a passive-marker
rule transporting phi*p with a flux related to p*J, but that would be an additional
constitutive closure. It would not by itself establish tensor transport, recovery,
or the reference configuration of newly occupied material. Division by phi to
construct a velocity would also need treatment near void and phase overshoots.

Consequently, neither the current zero-history growth rule nor an alternative
that conserves a weighted plastic-history integral is established as physically
correct by the phase equation. The latter integral is bookkeeping, not a required
conservation law. No new history transport law has been silently enabled.

This distinction is consistent with separate treatments of conserved surface
morphology and constitutive internal variables in the literature:

- *Phase field model of stress-induced surface instabilities:
  Surface diffusion*, Acta Materialia (2006):
  https://www.sciencedirect.com/science/article/abs/pii/S1359645405007184
  provides a conserved surface-diffusion/elastically coupled formulation; it
  does not validate our local virgin-Cu plastic-history rule.
- *Coupled diffusion-deformation multiphase field model for elastoplastic
  materials applied to the growth of Cu6Sn5*, Acta Materialia (2016):
  https://www.sciencedirect.com/science/article/pii/S1359645416300933
  derives coupled constitutive behavior from a postulated free energy and
  dissipation inequality. Its different transformation problem is not a direct
  calibration or endorsement of our surface-history closure.

These sources support the need for a constitutive specification; the conclusions
about missing variables above come directly from inspection of this repository.

## Implementation and next evidence

The existing flux is now exposed as `phase_flux` and reused in the weak form;
this is an algebraic refactor, not new physics. With --write-fields, future runs
save chemical_potential.xdmf and transport_old_phi.xdmf with HDF5 companions at
the requested snapshot times. They contain the new mu and OLD phi of the last
accepted phase increment, allowing J to be evaluated with its actual lagged
mobility. At t=0 the mu field is the initializer (zero), not an equilibrated
chemical potential. Snapshots more widely spaced than dt cannot reconstruct
the full integrated transport between them. These fields are not past history
that can be recreated from contour files alone.

Before implementing a physical history update, specify what the internal variables
represent as the boundary migrates: lattice-attached deformation history versus
history of material joining/leaving the modeled solid. Define the corresponding
reference-state/attachment and recovery assumptions, then check their thermodynamic
consistency and sensitivity. Surface diffusion alone supplies none of those laws.
The existing model remains explicitly experimental. No production rerun is needed
solely for the new exports and no alternative law is selected without justification.

## Explicit local-inheritance sensitivity experiment

Added an optional `local_inherit` policy for comparison, not as the new physical
default. In a partially occupied cell with retained Cu it gives newly added Cu
the same intrinsic plastic strain and equivalent plastic strain as that cell's
existing Cu. A previously empty cell still starts virgin. Both policies clear
history on complete removal and retain intrinsic history on partial loss.
No history is transported from a neighboring cell and no recovery law is added.

This changes only the partial-growth mixing assumption:

- `virgin_at_reference`: old history multiplied by min(f_old,f_new)/f_new.
- `local_inherit`: old history retained when f_old>0 and f_new>0; zero otherwise.

The inherited weighted history assigned to gained Cu is reported separately.
The budget is prepared = before - removed + assigned_to_gained. This assigned
term is a constitutive assumption, not recovered history from removed material.
Neither policy is asserted to bracket the true answer or define an error bound.

A prescribed, volume-preserving tilt/reversal on an8x8-per-layer mesh produced
identical first-step results and a second-step maximum displacement difference
6.33e-5 nm, maximum equivalent-plastic-strain difference2.75e-6, and relative Cu
stored-energy difference-4.22e-6 (virgin minus inherited). These synthetic numbers
are not annealing predictions. Tests verify budgets, virgin empty-cell handling,
partial loss, complete loss, yield consistency, and immutable input states.

The explicit paired pilot `--study history` enables this comparison during real
phase evolution. Both cases use dt0.25 s and mechanics updates0.5 s on the same
practical mesh. This measures closure sensitivity; it cannot choose a physically
correct policy without additional constitutive justification or evidence.
The normal pilot and default engine policies are unchanged.

## Outcome of the actual 10 s history-policy pilot

The paired run completed but did not exercise the distinguishing history rule:
local_inherit assigned zero positive equivalent-plastic-strain history to gained
Cu at every update. The maximum contour difference is1.88e-12 nm. This is not
validation of either policy or evidence of general insensitivity. It means that
this trajectory's growth did not encounter retained positive history under the
implemented cellwise rule. The prescribed-geometry reversal test remains the
positive activation example; it is not a physical anneal prediction.

Automated paired reviews now include cumulative history budgets and the number
of updates with positive history assigned on growth. Nonzero assignment shows
activation, not physical validity; zero assignment makes a near-equality comparison
uninformative about the difference between the closures. Keep the existing
exploratory default without promoting its assumption to established physics.

## Regrowth is not sufficient for closure activation

Exact saved-graph integration shows refilling of previously vacated initial volume
in both the10 s and100 s trajectories. Cumulative refill is0.001844% and0.009184%
of initial Cu volume, respectively. Yet the10 s inherited-history assignment is
zero. Thus neither a visually reversing interface nor positive geometric refill
proves that the history-mixing closure has been exercised.

New `growth_overlap` records distinguish gain into empty cells from gain with
retained accumulated plastic strain above/below1e-12. The threshold is diagnostic,
not a constitutive cutoff. An unthresholded potential local-history assignment
is also calculated under either policy. This avoids needing to rerun a comparison
just to discover that the distinguishing mechanism never activated. It does not
supply a missing material transport or recovery law. Existing100 s plastic-state
snapshots are insufficient to reconstruct this diagnostic retrospectively.

## Prescribed saved-shape replay

`replay_history_policies.py` offers a bounded diagnostic replay:12x12 mechanics,
four thermal increments, at most20 evenly selected saved graph updates, no phase
solve. Both policies use the same prescribed graphs and initial mechanical state.
Budget, nonnegative loading, yield consistency and unchanged initial-state checks
are enforced. It writes incremental histories and a final summary only after all
steps pass; a missing summary means the replay did not finish successfully.

The100 s saved-shape replay activated local inheritance in12 steps, with maximum
displacement difference0.002566 nm and Cu stored-energy relative difference0.003058%.
This is not the production history: the first activation at sampled time5.5 s
contrasts with the inactive original10 s test. Mesh resolution and sampled load
path differ; therefore activation timing and magnitude cannot be transferred to
the original simulation. This replay verifies an exercised computational branch,
not a physically preferred closure or a predicted surface-evolution difference.

## Replay controls and the interpretation limit

Replay now exposes --mesh-n, --max-updates and --thermal-steps (defaults12,20,4).
Source hashes and selected source times are saved automatically. This prevents
silently treating changed discretization/path sampling as a constitutive effect.

The controlled10 s replay set uses the same source geometry in four cases:
12x12/all20 updates/4 thermal increments;12x12/4 updates/4 increments;
8x8/all20/4; and12x12/all20/40. Full-path small meshes activate at1 s; sparse
sampling first observes activation at3.5 s. Raising thermal increments to40 does
not remove the small-mesh activation. This rules out low thermal-increment count
alone as its explanation in the tested12x12 case, not in all possible settings.

Do not interpret these replay differences as production-model uncertainty or
choose a physical history rule from them. Mesh/path controls alter the regions
where growth encounters accumulated plastic strain. The full80x80 actual10 s
comparison remains inactive. The physical attachment/history law still needs
independent constitutive justification. No further numerical refinement or
production replay is automatically requested by this diagnostic result.

## Attachment reference state is a separate unresolved choice

The current growth rule sets plastic history but not a new stress-free reference
configuration. Zero new plastic strain does not imply zero stress at attachment.
A candidate reference-strain offset must be separate from traceless J2 plastic
strain. Distinct old/new histories can also have the same mean stress as an
averaged history but different stored elastic energy, which matters for the
phase-driving energy. See ATTACHMENT_STATE.md for equations, primary sources,
passing isolated checks, and the bounded next implementation steps. This is not
a silent switch to stress-free attachment or a claim of physical validation.
