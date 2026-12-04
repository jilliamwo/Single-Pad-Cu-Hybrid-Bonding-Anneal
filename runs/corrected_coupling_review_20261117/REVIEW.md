# Effect of mechanical feedback

Matched 100 s holds with matching model configuration and initial phase within 1e-10 nodal tolerance.

| Phase driving | Graph RMS difference from two-way (nm) | Maximum difference (nm) |
|---|---:|---:|
| Evolving mechanical feedback | 0 | 0 |
| Fixed initial mechanical force | 0.0343291 | 0.0782798 |
| No mechanical phase force | 0.0234198 | 0.0567085 |

| Phase driving | Contour RMS difference (nm) | Maximum contour difference (nm) |
|---|---:|---:|
| Evolving mechanical feedback | 0 | 0 |
| Fixed initial mechanical force | 0.0334035 | 0.0786819 |
| No mechanical phase force | 0.0227163 | 0.0493971 |

The reference graph is the mass-equivalent geometry supplied to mechanics, not the deformed surface or phi=0.5 contour.

Two-way acceptance uses stored energy plus plastic dissipation. The fixed-force control uses phase potential plus the fixed linear mechanical potential; the no-force control uses phase potential alone. Passive FEA stored energy and dissipation are recorded in both controls but do not define their phase driving or acceptance.

Frozen force is the initial variational derivative, not the archived ANSYS sampled-W law. Controls retain the same thermally initialized phase and evolve passive diagnostic FEA but do not feed its updated force back into phase. No contact or bond formation is inferred.

The small mesh, local spatial plastic history and assumed smoothing/reference temperature still limit physical interpretation. These differences measure model sensitivity, not experimental accuracy.
