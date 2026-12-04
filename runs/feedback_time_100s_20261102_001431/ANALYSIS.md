# Coupled timestep sensitivity: 100 s review

Both cases completed without rejected steps or solver rebuilds. The base case
used 400 phase steps at 0.25 s, and the half-step case used 800 at 0.125 s.
Both performed 200 mechanics updates at identical physical times every 0.5 s.
Only dt_s, min_dt_s, and max_dt_s differ in resolved model configurations.
Initial sampled contours and energy arrays agree exactly. The base final surface
reproduces the previous 100 s feedback case within 6.4e-12 nm.

| Base minus half timestep | Difference |
|---|---:|
| Surface RMS | 0.0005324 nm |
| Maximum surface difference (r=245 nm) | 0.0010811 nm |
| Center | -0.0005855 nm |
| Edge | +0.0010712 nm |
| Sampled energy relative L2 | 0.005105% |
| Maximum equivalent plastic strain | 6.089e-6 |

Compare with the earlier same-dt feedback-versus-frozen differences: 0.005225 nm
RMS, 0.023365 nm at the edge, and -0.0004786 nm at the center. The measured
coupled timestep shift is about 10.2% of the RMS feedback effect, 4.6% of the edge
effect, and 122% of the center effect. Thus edge feedback is larger than this
measured temporal sensitivity, while the tiny center effect is not yet established
as quantitatively reliable.

These ratios compare distinct studies; they are not uncertainty bounds on the
feedback difference. The frozen control was not rerun at the smaller timestep,
so error cancellation in a matched fine-dt feedback-minus-frozen pair is unknown.
Two timesteps also do not establish convergence order or the exact-solution error.
No universal numerical tolerance was specified; this report does not invent one.

Maximum phase-mass drift over either trajectory is below 1.9e-14. Maximum
mechanics-volume drift is about 1.0e-15. Intrinsic yield residuals remain below
8.1e-7 Pa. Maximum Newton iteration counts are 13 and 11. No contour samples are
missing. The half-step field still has small bound excursions; timestep halving
has not made the phase solution strictly bounded.

Total runtime was 3329.45 s (55.49 minutes). Base and half-step case runtimes were
2252.01 s and 1038.50 s, respectively. Base runtime is markedly different from
previous runs despite its reproducible solution. These wall times alone cannot
identify the cause or establish an algorithmic speed advantage for finer steps.
Do not extrapolate the previous short-run estimate or automatically halve dt again.

Practical conclusion: retain dt=0.25 s and 0.5 s mechanics updates as a documented
working baseline for current surface-shape exploration, not as a universally
converged setting. Retain the dt=0.125 s result as a sensitivity reference. Claims
about the sub-picometer center feedback effect need additional controlled evidence.
Existing static spatial checks do not validate the two-way spatial discretization.

Next priority is the physical interpretation and sensitivity of mass-equivalent
geometry and plastic-history mixing on the existing mesh, rather than another
longer or finer simulation. Their unvalidated assumptions are not resolved by
this timestep test. No additional production run is requested with this review.
