# Center-pit diagnosis and numerical correction

The roughly 0.5 nm center recession at 10 s was reproduced on a **flat**
interface with no mechanical driving and neutral wall energy. It is therefore
not evidence of physical stress relaxation, plasticity, or thermal contraction.

## Equation and mechanism

The implemented axisymmetric Cahn–Hilliard equations are, in normalized units,

```
phi_t = div_axis(M grad(mu))
mu = (3/sqrt(2)) [f'(phi) - epsilon^2 laplacian_axis(phi)] + mu_mechanics
f(phi) = phi^2 (1-phi)^2
M = kinetic_rate * 16 phi_old^2 (1-phi_old)^2
```

The weak forms include the cylindrical weight r. The axis has natural symmetry,
and phase mass has no flux through the external boundary. The outer wall's
phase-energy variation supplies a wetting boundary term; it is absent in the
neutral-wall control. Signs are consistent with descending the phase energy.

For a flat interface, chemical potential must be independent of radius, so
there must be no radial transport. With uniformly oriented P1 triangles,
interpolation of the tanh interface and the discrete variational derivative
break this invariance. The discrete chemical potential develops radial structure,
and the conservative diffusion equation transports material in response. This
creates a center pit even though the continuum interface is flat. Conservation
and decreasing discrete energy alone cannot detect this error.

## Controlled evidence (250 C, 5 nm interface width, 10 s)

All controls retain the 30x66 grid, with 40 rows in the surface region.

| Neutral-wall flat-interface discretization | Center change (nm) | Radial height range (nm) |
|---|---:|---:|
| Original uniformly oriented P1 triangles | -0.500868 | 0.829584 |
| Symmetric crossed P1 triangles | +0.000196 | 0.009137 |
| Tensor-product Q1 quadrilateral control | +0.000100 | 6.1e-13 |
| P2 triangles, diagnostic only | -0.011691 | 0.017955 |

The quadrilateral control confirms radial invariance independently. Crossed P1
still has a nonzero initial radial chemical-potential gradient (indeed its raw
gradient norm is larger than the original mesh's); do not claim it eliminates
all discrete chemical-potential errors. Its small-scale relaxation no longer
produces the large center pit. The gate is based on resulting contour error:
center change and radial range below 0.02 nm, with relative mass drift below
1e-10. This is a numerical regression tolerance, not an experimental uncertainty.
The crossed flat control also passes at 100 s: center change +0.000196 nm,
radial height range 0.009137 nm, and relative mass drift 1.06e-14.

On the original mesh, disabling mechanics, wall forcing, or both gives center
changes -0.499799, -0.500490, and -0.500091 nm respectively. The fully coupled
physical-normalization baseline gives -0.500182 nm. This isolates the dominant
center defect from those physical forcing terms.

## Implementation and verification

`run_model.py coupled` / `run_coupled.py` now default to crossed triangles on the
30x66 surface-focused grid. This adds cell-center nodes and doubles triangles
(3960 to 7920), without decreasing the grid spacing. The phase space remains P1;
the existing exact conservative column transfer and its transpose are retained.
The mechanics mesh, equations, material parameters, and initial thermal shape
are unchanged. `--phase-diagonal right` reproduces the historical triangulation.
Low-level verification defaults and existing study manifests explicitly retain
the historical option. `studies/symmetric_baseline.json` selects the correction.

The corrected coupled results are:

| Duration | Center change from thermal initial contour | Maximum relative mass drift | Rejections | Runtime |
|---|---:|---:|---:|---:|
| 10 s | -0.000138 nm | 9.58e-15 | 0 | 17.6 s |
| 100 s | +0.119512 nm | 9.69e-15 | 0 | 88.2 s |

At 100 s the center is at global z=999.161 nm, or 2.661 nm above the nominal
recessed Cu top. Each accepted coupled update passed the stored-energy plus
plastic-dissipation check. The independent column-mass and mechanics-volume
transfer tests also pass on crossed triangles.

Reproduce the regression gate with:

```
python new/validate_planar_axisymmetric.py
python new/validate_column_mass_transfer.py --diagonal crossed
```

Artifacts: `runs/center_transport_review/center_correction.png`,
`runs/center_fixed_coupled/evolution.html`, and
`runs/center_fixed_coupled_100s/evolution.html`.

## Limits and next action

This corrects the dominant center-pit artifact, not all spatial error. The
outer-wall groove and adjacent ridge persist, and the highest point remains
off-axis. Those are not proof of realistic hybrid bonding. Validate the wall
energy/contact-angle convention and the resulting morphology separately before
long anneals or new physical claims. No center-height constraint, smoothing of
the reported result, material fitting, or artificial upward force was added.
Older mesh comparisons and sensitivity studies remain useful diagnostic records,
but their apparent center recession must not be interpreted physically.
This default change is in the coupled driver; the separate historical one-way
phase driver has not been migrated and is not covered by these corrected runs.
Follow-up wall controls are documented in [WALL_ENERGY_AUDIT.md](WALL_ENERGY_AUDIT.md).
