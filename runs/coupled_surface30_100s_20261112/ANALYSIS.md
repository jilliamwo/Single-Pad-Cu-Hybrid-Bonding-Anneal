# Variational two-way benchmark review

Completed 217 accepted updates through 100 s with
0 rejected steps. Total benchmark energy changed by
-1.89062348e-15 J and decreased at every accepted update. Final relative phase-mass
drift is -6.680e-15. This is a small, local benchmark,
not a quantitative anneal prediction.

Unlike the inherited sampled-W driving term, this run uses the derivative of
re-equilibrated FEA incremental elastic/hardening/dissipation potential with respect to phase degrees of freedom:
phase -> column graph -> Cu fractions -> equilibrium, with derivatives passed
back through the transpose maps. A consistent weighted mass solve represents
the nodal derivative as mechanical chemical potential. The original phase
kinetics and interface/wall terms are retained; sampled-W forcing is disabled
only in this separate benchmark driver.

Independent finite-difference checks verify the complete energy derivative,
including geometry and transpose projection. Failed-step recovery is tested
against an uninterrupted smaller-step run. Numerical verification reports are
saved separately in new/verification_results.

## Scope

J2 plastic strain and hardening evolve. Stored hardening is H*p^2/2; incremental dissipation is Y*Delta_p. Each accepted update checks new stored energy plus dissipation against prior stored energy. Initial smoothing-induced plastic loading is recorded separately. Reference offsets and spatial cohort ratios remain fixed.

This run uses conservative C1 occupancy smoothing with half-width
0.2 nm at the ORIGINAL nominal Cu graph.
The smoothing changes the subcell representation but preserves graph volume.
Initial Cu keeps its spatial history/ratio fields; initially empty cells use
virgin original-reference Cu. Reference offsets and cohort ratios stay fixed;
plastic histories evolve only when plastic mode is enabled. Histories persist
locally on removal/regrowth: this is not a validated material-advection law.
The smoothing band must remain within the mechanical domain. Cell-edge crossings
are supported by the differentiable integral, without refining the mesh.

The benchmark includes interface/wall, elastic and quadratic hardening energy, with incremental plastic dissipation. This is an explicit local spatial-memory model, not verified physical transport of history.
Heat flow, contact and bond formation are not included. The 22 C thermal
reference remains an unverified input. This is not a full anneal prediction.
Energy decrease is checked by acceptance, not asserted as an unconditional
stability theorem. Phase bounds and mesh convergence are not guaranteed.

Open variational_overview.png for the plots. ParaView: phi.xdmf and
mechanical_chemical_potential.xdmf, with their H5 companions. Coordinates are
normalized by 500 nm; phase z is measured from the Cu bottom. final_fields.npz
contains diagnostics, not a supported restart. analysis.zip excludes large
field files and images; it contains source, configuration and numerical reports.
