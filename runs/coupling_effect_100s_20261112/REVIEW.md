# Effect of mechanical feedback

Matched 100 s holds with matching model configuration and initial phase within 1e-10 nodal tolerance.

| Phase driving | Graph RMS difference from two-way (nm) | Maximum difference (nm) |
|---|---:|---:|
| Evolving mechanical feedback | 0 | 0 |
| Fixed initial mechanical force | 0.380692 | 0.82961 |
| No mechanical phase force | 0.282718 | 0.612136 |

The reference graph is the mass-equivalent geometry supplied to mechanics, not the deformed surface or phi=0.5 contour.

Two-way acceptance uses stored energy plus plastic dissipation. The fixed-force control uses phase potential plus the fixed linear mechanical potential; the no-force control uses phase potential alone. Passive FEA stored energy and dissipation are recorded in both controls but do not define their phase driving or acceptance.

Frozen force is the initial variational derivative, not the archived ANSYS sampled-W law. Controls evolve passive diagnostic FEA but do not feed its updated force back into phase. No contact or bond formation is inferred.

The small mesh, local spatial plastic history and assumed smoothing/reference temperature still limit physical interpretation. These differences measure model sensitivity, not experimental accuracy.

The earlier two-way maximum-step sensitivity (1 s versus 0.5 s) was 0.0545 nm
RMS. The 0.3807 nm feedback effect is larger than that particular numerical
sensitivity, without proving convergence. Most approximately +/-6 nm motion
persists in the no-force control, indicating interface/wall driving dominates
motion in this model while feedback modifies the profile. Coarse-mesh surface
oscillations are not validated physical patterns.

Later phase mesh checks changed the profile by 2.644 nm RMS, larger than the feedback effect reported here. These 20x44 control differences are not spatially established; see ../phase_mesh_review_20261112.
