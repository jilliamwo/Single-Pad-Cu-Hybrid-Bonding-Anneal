# Small prescribed-geometry history replay

Replayed20 of the200 saved reference-geometry updates from the100 s feedback run
on a12x12-per-layer mechanics mesh, using four initial thermal load increments.
Both policies receive identical geometry and occupancy at every replay step.
No phase solve was performed. This intentionally changes mechanical resolution,
load-path discretization, and geometry-update sampling from the production run.

The local-inheritance rule assigned positive history in12 replay updates, first
at the sampled source time5.5 s. Thus this replay supplies a positive activation
example using shapes from the actual trajectory. It DOES NOT demonstrate that
the original80x80 mechanics run activates at5.5 s: the original10 s policy study
had zero assignment. Activation can depend on the mechanics discretization and
sampling, so the coarse replay cannot establish when or whether the original
later trajectory activates. Its positive activation is an implementation diagnostic.

| Replay sensitivity | Result |
|---|---:|
| Largest displacement difference over the replay |0.002566 nm|
| Largest equivalent-plastic-strain difference |0.0009812|
| Largest absolute relative Cu stored-energy difference |0.003058%|

At the final shape, virgin minus local-inherited Cu energy differs by-0.003058%.
Neither policy is selected as physically correct. Both satisfy the prescribed
history budgets, nonnegative mechanical loading increment, and intrinsic yield
consistency checks. Caller initial state remains unchanged.

These are mechanics differences on prescribed shapes, NOT differences in phase
surface evolution. The mechanical displacement is not added onto the supplied
surface. Small global energy differences also do not bound local driving-energy
or stress differences. No material-history transport, recovery, or new physical
law has been established by this replay.

Decision: retain the existing exploratory default and record policy sensitivity
as an unresolved constitutive/discretization issue. The replay and the earlier
analytic regrowth test provide positive activation cases, while the actual10 s
run provides an inactive case. Both are needed for evaluating future model changes.
A long paired rerun is not automatically requested on the strength of this coarse
screen. No further refinement or production simulation is required for this review.

Artifacts: replay_history.json includes both budgets/overlap diagnostics at each
step; summary.json records settings, checks and limitations; replay_comparison.png
plots mechanics differences against source geometry time. source_hashes.json
identifies the replay code and prescribed geometry input.
