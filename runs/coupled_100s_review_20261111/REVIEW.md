# Working two-way model review

Both 100 s isothermal holds completed on the same small mesh with evolving J2
plasticity and conservative regularized geometry. Maximum steps 1 s / 0.5 s
required 119 / 217 accepted updates and 55.9 / 79.7 wall seconds; no rejections.
Maximum mass drifts were below 8e-15. Stored energy plus incremental dissipation
passed acceptance at every update. Final reference graph differences were
0.0545 nm RMS and 0.1322 nm maximum; this is pairwise sensitivity, not convergence.

The 0.5 s case's geometry change ranged from -6.106 to +6.073 nm. This is the
mass-equivalent reference graph, not a phi=0.5 contour or deformed surface.
The browser shows this graph and the saved phase field separately. Phase
extrema were approximately -0.019 and 1.018; display colors clip only the image.

The initial attempt without headroom stopped at 29.28 s. The physical dielectric
still ends at 1000 nm; four coarse void rows now extend mechanics to 1050 nm.
The original zero-headroom baseline checks pass. Extended-domain incremental
energy derivatives match finite differences to about 4e-7 relative error.
CLI checks cover step growth, visual exports, protected output and retained
partial diagnostics on failure. Browser JavaScript was exercised for initialization,
phase/geometry rendering, slider updates and playback controls using a mock DOM;
this was not a full browser screenshot test.

This delivers a working experimental model, not a calibrated contact/bonding
prediction. Local plastic history is spatial memory, smoothing is assumed,
and 22 C stress-free reference is unverified. No heat ramp, creep, contact or
bond formation is implemented. No fine-mesh production run is required.
