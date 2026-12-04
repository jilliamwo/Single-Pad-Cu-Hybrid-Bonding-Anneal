"""Regression gate for nonphysical center pits in the axisymmetric phase solver."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from diagnose_center_transport import run


def main():
    # 0.02 nm is 0.4% of the 5 nm interface width and 25 times smaller
    # than the historical center artifact. This is not a physical accuracy bound.
    tolerance_nm = .02
    with TemporaryDirectory() as temp:
        reports = {cell: run(1, 'flat', Path(temp)/cell, cell)
                   for cell in ('right', 'crossed', 'quad')}
        reports['crossed_100s'] = run(1, 'flat', Path(temp)/'crossed_100s', 'crossed', 100.)
    for cell in ('crossed', 'quad', 'crossed_100s'):
        assert abs(reports[cell]['center_change_nm']) < tolerance_nm
        assert reports[cell]['radial_height_range_nm'] < tolerance_nm
        assert abs(reports[cell]['mass_drift']) < 1e-10
    assert abs(reports['right']['center_change_nm']) > .1, 'Historical defect not reproduced'
    assert reports['quad']['initial_radial_mu_gradient_norm'] < 1e-8
    report = dict(passed=True, tolerance_nm=tolerance_nm, cases=reports,
                  scope='Flat neutral-wall interface, no mechanics, same 30x66 grid; Q1 quadrilateral is an independent tensor-product control. Crossed P1 is a bounded correction, not exact planar invariance or full mesh convergence.')
    Path('new/verification_results/planar_axisymmetric.json').write_text(json.dumps(report,indent=2)+'\n')
    print('Planar axisymmetric gate passed')


if __name__ == '__main__':
    main()
