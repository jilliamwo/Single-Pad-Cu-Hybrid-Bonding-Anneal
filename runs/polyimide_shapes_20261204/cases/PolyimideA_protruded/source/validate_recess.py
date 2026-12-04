"""Verify recess geometry, native energy-transfer support, and zero-recess run."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from tempfile import TemporaryDirectory
from dataclasses import replace
import json
import numpy as np
from model_config import smoke_config
from static_coupling import build_static_mechanics
from thermoelastic_solver import ReferenceGeometry
from run_variational_demo import run


def main():
    checks=[]
    for recess in (1.,3.5,7.):
        g=ReferenceGeometry(recess_nm=recess,headroom_nm=50)
        config=replace(smoke_config(),recess_nm=recess,mechanics_nr=8,mechanics_nz=8)
        static=build_static_mechanics(config)
        expected=np.pi*(250e-9)**2*((500-recess)*1e-9)
        np.testing.assert_allclose(static.native_result.stats['Cu_volume_m3'],expected,rtol=1e-10,atol=0)
        np.testing.assert_allclose(static.surface_height(static.radii)-static.uz,(500-recess)/500,rtol=0,atol=1e-14)
        # Ensure source support ends at the requested Cu top, not 996.5 nm.
        top=(500-recess)/500
        samples=static.sample_energy(np.array([[.25,top-1e-4],[.25,top+1e-4]]))
        assert np.isfinite(samples[0]) and samples[0]>0 and samples[1]==0
        checks.append({'recess_nm':recess,'volume_relative_error':float(static.native_result.stats['Cu_volume_m3']/expected-1),'energy_support_checked':True})
    with TemporaryDirectory(prefix='zero-recess-') as tmp:
        run(tmp,regularized=True,plastic_evolution=True,headroom_nm=50,recess_nm=0.)
        summary=json.loads((Path(tmp)/'summary.json').read_text());assert summary['completed']
        graph=np.genfromtxt(Path(tmp)/'geometry_history.csv',delimiter=',',names=True)
        np.testing.assert_allclose(graph['reference_graph_z_nm'][graph['time_s']==0],1000,rtol=0,atol=1e-10)
    report={'passed':True,'cases':checks,'checks':['Cu volume matches cylinder height minus recess','static phase initialization follows requested Cu top','native energy transfer respects varying Cu support','zero-recess coupled case completes with headroom']}
    Path('new/verification_results/recess_geometry.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS: recess geometry and transfer')


if __name__=='__main__':main()
