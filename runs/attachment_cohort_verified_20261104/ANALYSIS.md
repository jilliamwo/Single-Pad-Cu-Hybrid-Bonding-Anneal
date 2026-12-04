# Spatial attachment-cohort demo review

Both attachment options completed four real phase/mechanics updates through
0.1 s with no rejected steps, ending with five independently stored Cu cohorts.
Relative mass drift is below 2e-15. The small demonstration completed in 6.6 s
on this machine (not a production runtime estimate).

The final surface RMS difference is 1.16e-6 nm; maximum difference is 3.36e-6 nm.
The sampled mechanical-energy relative L2 difference is 0.0318%. This demonstrates
that the separate attachment states reach the phase coupling; it does not resolve
a physically meaningful difference between attachment hypotheses.

Meshes are intentionally coarse: mechanics 8 by 8 per main layer and phase
20 by 44. Phi spans approximately -0.00239 to 1.00664. The surface changes in this
smoke test must not be treated as converged annealing predictions. The 22 C
stress-free reference remains unverified against ANSYS. Neither local birth rule
nor proportional cohort removal is established by diffusion physics. Previously
empty-cell stress-free birth uses the prior residual-void displacement extension.

Verification separately passed: native spatial J2 agreement; identical-cohort
splitting; stress-free birth strain; independent retained histories; failed solve
and failed coupled-trial rollback/retry; stale commit and cohort cap rejection;
and existing fractional mechanics/feedback regressions.

View surface_demo.gif for the coarse contour evolution. In either case folder,
open phi.xdmf and mechanical_energy.xdmf for time-dependent ParaView fields;
final_mechanics.xdmf contains final displacement, energy and cohort fractions.
The archive includes diagnostics/source, not H5/XDMF or the GIF.
