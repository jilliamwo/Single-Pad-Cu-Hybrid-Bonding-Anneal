# Variational two-way benchmark review

Completed 4 accepted updates through 0.001 s with
0 rejected steps. Total benchmark energy changed by
-1.42823564e-17 J and decreased at every accepted update. Final relative phase-mass
drift is 5.889e-15. This is a small, local benchmark,
not a quantitative anneal prediction.

Unlike the inherited sampled-W driving term, this run uses the derivative of
re-equilibrated FEA elastic energy with respect to phase degrees of freedom:
phase -> column graph -> Cu fractions -> equilibrium, with derivatives passed
back through the transpose maps. A consistent weighted mass solve represents
the nodal derivative as mechanical chemical potential. The original phase
kinetics and interface/wall terms are retained; sampled-W forcing is disabled
only in this separate benchmark driver.

Independent directional finite differences agree with the full derivative to
about 2.9e-6 relative error at the smallest tested perturbation. Geometry-map
and transpose-transfer tests pass. A failure injected after a trial mechanics
solve recovers identically to an uninterrupted smaller-step run, including the
phase field, force field and energy history. The archived model regression passes.

## Scope

Material reference offsets, plastic strain, hardening and local cohort ratios
are frozen during this run. New occupancy outside the established support is
rejected; a surface coinciding with a cell edge has no specified two-sided
derivative and is also rejected. The initial reference surface is manufactured
approximately 0.94–1.15 nm above the original Cu top to avoid that kink. The
initial plastic state comes from the native thermal/mechanical model; no new
plastic flow is enabled during the four phase steps.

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
