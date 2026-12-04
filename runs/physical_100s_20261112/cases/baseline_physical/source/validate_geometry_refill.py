"""Analytic checks of exact initial-graph refill integration; no FEA solve."""
import json
from pathlib import Path
import numpy as np
from audit_geometry_turnover import refill_initial_volume


def main():
    r=np.array([0.,.5]);initial=np.ones(2)
    # Uniform recovery of half a unit over radius0.5: .5 * integral r dr.
    np.testing.assert_allclose(refill_initial_volume(r,np.zeros(2),np.full(2,.5),initial),.0625)
    assert refill_initial_volume(r,initial,initial+1,initial)==0
    assert refill_initial_volume(r,initial,initial-.5,initial)==0
    assert refill_initial_volume(r,initial,initial,initial)==0
    # Recovery clips at initial height, with a crossing inside a segment.
    # current=4r, previous=0, initial=1: integral_0^.25 4r^2 dr + integral_.25^.5 r dr.
    expected=4*.25**3/3+(.5**2-.25**2)/2
    np.testing.assert_allclose(refill_initial_volume(r,np.zeros(2),np.array([0.,2.]),initial),expected)
    fine=np.linspace(0,.5,101)
    np.testing.assert_allclose(refill_initial_volume(fine,np.zeros(101),4*fine,np.ones(101)),expected)
    report={'passed':True,'checks':['uniform refill analytic integral','no refill for growth above initial graph','no refill on erosion or no change','interior crossing clips exactly','subdivision invariance']}
    Path('new/verification_results/geometry_refill.json').write_text(json.dumps(report,indent=2)+'\n');print(report)

if __name__=='__main__':main()
