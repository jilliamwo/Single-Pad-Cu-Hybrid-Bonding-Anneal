# Saved-geometry regrowth screen

The saved reference graphs contain geometric refilling from t=1 s onward:

| Trajectory | Updates with refill above threshold | Cumulative refilled initial volume / initial Cu volume |
|---|---:|---:|
| 10 s history-policy run, virgin case |19 of20|0.001844%|
| 100 s feedback run |199 of200|0.009184%|

Refill is the exact radial integral of positive changes in the portion of the
current graph below the initial graph. Piecewise-linear segments are split at
all relevant crossings before integration. Event counting uses a relative volume
threshold1e-12; the integral itself is not thresholded. Repeated filling counts
again, so this is not a count of unique material or atoms. The supported baseline
geometry is checked against the recorded initial volume.

The10 s history study already had refilling, yet its inherited plastic-history
assignment was zero. Geometric reversal is therefore insufficient to establish
policy activation. It must overlap retained nonzero plastic history under the
cellwise constitutive rule. Graph-level and cell-level changes are also distinct:
subcell gains and losses can cancel within a fractional cell.

The100 s graphs cannot reveal whether the later refilling intersects plastified
Cu: intermediate plastic-strain fields were not saved. A longer history-policy
run is not justified solely by the presence of regrowth in these graphs.

New trial diagnostics `growth_overlap` partition gained cell volume into previously
empty cells, retained Cu with p>1e-12, and retained Cu with p<=1e-12. This threshold
is diagnostic only. A separate unthresholded potential-history-assignment integral
is reported even for the virgin policy; it detects whether local inheritance
could differ before actually changing the rule. It is not physical-history transport.
The partition sums to total gained volume, and for local inheritance its potential
assignment equals the assigned term in the existing history budget.

Analytic refill checks, fractional mechanics regressions, and prescribed-history
activation tests verify these diagnostics. Governing equations, meshes, default
history policy, and production settings remain unchanged. No new production run
was performed or requested for this screen.
