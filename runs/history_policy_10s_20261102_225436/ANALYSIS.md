# Ten-second history-policy comparison: inactive distinguishing mechanism

Both cases completed40 phase steps and20 mechanics updates without rejection.
The study correctly selected virgin_at_reference versus local_inherit, with
identical initial contours, energy, mesh and physical update schedule.
Total runtime was183.52 s (3.06 minutes).

Final contour difference is6.85e-13 nm RMS and1.88e-12 nm maximum, effectively
numerical precision here. Sampled energy relative L2 difference is1.57e-9;
maximum equivalent plastic strain difference is2.30e-10.

The crucial diagnostic is not the near-zero contour difference: the cumulative
weighted plastic history assigned to gained Cu by local_inherit is exactly zero
at every update. Under the implemented rule, growing Cu therefore has no positive
local accumulated history to inherit (or its cell was previously empty). The
trajectory did not exercise the mechanism that distinguishes the two closures.
The earlier prescribed-shape reversal test did exercise it and produced a
nonzero difference. This real trajectory is consequently not evidence that the
policies are generally equivalent or physically correct.

Bookkeeping, normalized by initial Cu volume:

| Quantity | Virgin rule | Local inheritance |
|---|---:|---:|
| Cumulative gained Cu volume fraction |0.000545598|0.000545598|
| Cumulative lost Cu volume fraction |0.000545598|0.000545598|
| Removed weighted equivalent plastic strain |1.24224e-5|1.24224e-5|
| Assigned history on growth |0|0|
| Mechanical-loading contribution |4.88938e-5|4.88938e-5|
| Initial weighted equivalent plastic strain |0.00216111|0.00216111|
| Final weighted equivalent plastic strain |0.00219758|0.00219758|

Weighted equivalent plastic strain is bookkeeping, not plastic work, dissipation,
or an invariant that must be conserved. Gained/lost volume counts repeated cell
changes; it is not a count of distinct atoms. The balance residual is below
3.1e-18 after division by Cu volume. Mass drift remains near roundoff.

Decision: retain the existing virgin-at-reference exploratory default, with its
physical limitation explicitly stated. There is no basis to switch policies,
claim insensitivity in other histories, or run a longer identical comparison
solely hoping to activate the mechanism. No additional production run is requested.

Future validation must distinguish geometry trajectories that actually regrow
previously plastified material from those that do not, and specify the attachment,
lattice-history and recovery interpretation independently of the diffusion law.
The automated review now reports history-policy activation so this distinction
cannot be overlooked when reading a small surface difference.
