# Controlled replay checks: why closure activation changed

All four cases use the SAME saved 10 s geometry from history_virgin, prescribe
identical shapes to the two policies within each case, and perform no phase solve.
Only one replay control is changed relative to mesh12_all at a time. Source file
hashes and resolved settings were checked. Every solve passed history-budget,
nonnegative-loading, yield-consistency and input-immutability checks.

| Case | Mesh per layer | Geometry updates | Thermal increments | Positive assignments | First sampled activation | Max displacement difference |
|---|---:|---:|---:|---:|---:|---:|
| mesh12_all |12x12|20|4|19|1.0 s|0.007066 nm|
| mesh12_sparse |12x12|4|4|3|3.5 s|0.004410 nm|
| mesh8_all |8x8|20|4|19|1.0 s|0.004358 nm|
| mesh12_thermal40 |12x12|20|40|19|1.0 s|0.007058 nm|

These are differences in mechanical displacement between history policies, NOT
predicted phase-surface differences. Geometry is prescribed and identical.
Maximum relative Cu-energy differences range from0.000957% to0.003558% in these
cases. Small global energy differences do not bound local stresses or phase-driving
energy differences. No error bar on the production model is obtained.

Findings:

1. Skipping updates delays the first observable activation simply because no
   intermediate shapes are solved. It also changes the constitutive path and the
   measured policy sensitivity. Do not infer physical activation time from sparse
   replay times or treat that replay as the original loading history.
2. Both small meshes activate despite the original80x80 paired run being inactive.
   Changing coarse mechanics resolution changes the magnitude of the response.
   No spatial convergence is established by comparing8 and12 cells. The difference
   from the production result cannot be repaired by declaring either coarse policy
   response to be the correct physical answer.
3. Raising thermal loading increments from4 to40 at fixed12x12 mesh and all20
   geometry updates leaves activation unchanged and only slightly changes the
   maximum displacement-policy difference. Reduced initial thermal increments
   alone do not explain the coarse replay's positive activation in this test.

Decision: retain these as implementation regression/activation cases only.
They do not justify changing the default history rule, requesting a fine mesh,
or choosing a physically preferred closure. The production10 s pilot remains
an inactive-policy comparison; the current model's material attachment/history
assumption remains experimental. Stop using sampled coarse replay differences
as estimates of production uncertainty. Preserve source time selection, mesh,
and thermal loading explicitly in any future replay comparison.

No additional production simulation is requested. The remaining physical task
is to specify and validate the material attachment/reference-state interpretation,
not to select a policy because it gives small or large differences on a coarse mesh.
