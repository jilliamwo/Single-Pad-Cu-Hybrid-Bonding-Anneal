# Variational two-way benchmark review

Completed 4 accepted updates through 0.001 s with
0 rejected steps. Total benchmark energy changed by
-1.80620454e-17 J and decreased at every accepted update. Final relative phase-mass
drift is 3.341e-16. This is a small, local benchmark,
not a quantitative anneal prediction.

Unlike the inherited sampled-W driving term, this run uses the derivative of
re-equilibrated FEA elastic energy with respect to phase degrees of freedom:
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

Material reference offsets, plastic strain, hardening and local cohort ratios
are frozen during this run. The initial plastic state comes from the native
thermal/mechanical model; no new plastic flow is enabled during phase steps.

This run uses conservative C1 occupancy smoothing with half-width
0.2 nm at the ORIGINAL nominal Cu graph.
The smoothing changes the subcell representation but preserves graph volume.
Initial Cu keeps its spatial history/ratio fields; initially empty cells use
zero-history original-reference elastic Cu. These fields stay fixed on removal
and regrowth, so this is not a material-advection or validated physical birth law.
The smoothing band must remain within the mechanical domain. Cell-edge crossings
are supported by the differentiable integral, without refining the mesh.

The benchmark energy is interface/wall potential plus FEA elastic energy at
fixed temperature. It does not include transported hardening energy, birth work,
plastic dissipation, heat flow, contact or bond formation. It establishes a
consistent local elastic coupling, not the complete thermodynamic anneal model.
Energy decrease is checked by acceptance, not asserted as an unconditional
stability theorem. Phase bounds and mesh convergence are not guaranteed.

Open variational_overview.png for the plots. ParaView: phi.xdmf and
mechanical_chemical_potential.xdmf, with their H5 companions. Coordinates are
normalized by 500 nm; phase z is measured from the Cu bottom. final_fields.npz
contains diagnostics, not a supported restart. analysis.zip excludes large
field files and images; it contains source, configuration and numerical reports.
