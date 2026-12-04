# 100-second two-way feedback review

Both cases completed 400 fixed 0.25 s phase steps without rejection or solver
rebuild. The updated case completed 200 mechanics solves at 0.5 s intervals.
Initial contours and mapped energy arrays agree exactly. Both phase and energy
XDMF series contain 101 snapshots from 0 through 100 s. Runtime was 768.49 s
(12.81 minutes), including 561.69 s updated and 175.13 s frozen case runtime.

| Updated minus frozen at 100 s | Result |
|---|---:|
| Surface RMS difference |0.005225 nm|
| Maximum surface difference, at pad edge |0.023365 nm|
| Center difference |-0.000479 nm|
| Sampled energy relative L 2 difference |4.239%|
| Maximum equivalent plastic strain difference |0.015838|

The contour edge recedes 7.09781 nm with feedback versus 7.12118 nm with frozen
energy. Feedback reduces recession by 0.328% here. The center moves down 0.19033 nm
and remains 2.31174 nm below the INITIAL deformed dielectric edge. This reference
is not an instantaneous gap to an evolving dielectric surface.

The feedback effect grows from 0.01056 nm maximum at 10 s to 0.02337 nm at 100 s;
it has not grown proportionally with time. No claim of long-time saturation is
justified. The 0.5 s update interval was tested against 0.25 s only through 10 s,
not over this full 100 s trajectory. Earlier static mesh/time checks do not prove
convergence of the complete two-way model.

Maximum phase-mass drift over the trajectories is below 1.9e-14. Updated mechanics
volume drift is below 1.1e-15. Maximum intrinsic yield residual across the 200
updates is 7.23e-7 Pa; maximum Newton count is 16. No contour points are missing.

Initial/final Cu stored elastic energies:3.59238e-14 /3.54570e-14 J (about 1.30%
decrease). Total stored elastic energy:1.27479e-13 /1.24525e-13 J (about 2.32%
decrease). Maximum equivalent plastic strain grows 0.03912 to 0.05496. These are
stored-energy and history diagnostics, not a total energy balance or plastic
dissipation measure; growth/loss history mixing also changes the state.

The final phase field has small excursions: minimum -7.05e-5 and maximum 1.000207.
Exact integration of the final P 1 field outside[0,1] gives total excursion content
about 4.93e-9 of phase mass (frozen:5.17e-9). This is globally tiny, but does not
bound local surface or stress error. No clipping or solver change was applied.
Clipping would change conserved mass and must not be used to conceal overshoot.
See each case's phase_bounds_audit.json for the direct integration results.

The mass-equivalent versus contour surface discrepancy reaches 0.24013 nm during
the run and is 0.18738 nm at its end. This is substantially larger than the feedback
signal. It is a representation difference, not a known error bar. Virgin-Cu
history mixing, fixed column coordinates, and the unverified 22 C reference remain
physical assumptions. The run demonstrates a working numerical coupling, not a
fully physically validated bonding model. Contact, creep, and transient heating
are still outside the implementation.

Milestone: the two-way and frozen-control model now complete the established 100 s
horizon on the practical mesh with field playback and reproducible diagnostics.
Do not extend to 7000 s merely because this run completes. Next work should address
coupled time/update sensitivity and the physical geometry/history assumptions,
using this run as a baseline. No additional production run is requested in this
review.

Visuals: feedback_review.png compares both contours and their difference;
anneal_surface.gif animates 101 saved contour frames. Full phi and mapped energy
fields can be opened from each case's XDMF files with their HDF 5 companions.
