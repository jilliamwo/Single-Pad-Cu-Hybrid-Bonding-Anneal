"""Verify fixed-force controls, shared first update and unchanged two-way results."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from tempfile import TemporaryDirectory
import json
import numpy as np
from run_variational_demo import run


def main():
    with TemporaryDirectory(prefix='driving-controls-') as tmp:
        root=Path(tmp);fields={};rows={}
        for mode in ('two-way','frozen','none'):
            out=root/mode
            run(out,regularized=True,plastic_evolution=True,driving_mode=mode)
            with np.load(out/'final_fields.npz') as f:fields[mode]={k:f[k].copy() for k in f.files}
            rows[mode]=np.genfromtxt(out/'energy_history.csv',delimiter=',',names=True)
            assert np.max(abs(rows[mode]['relative_mass_drift']))<1e-10
            assert np.all(np.diff(rows[mode]['acceptance_potential_J'])<=6e-25)
        # Default path must reproduce the saved pre-control verification result.
        with np.load('runs/regularized_plastic_verified_20261111/final_fields.npz') as original:
            np.testing.assert_allclose(fields['two-way']['phase'],original['phase'],rtol=0,atol=1e-10)
        np.testing.assert_allclose(rows['frozen']['phase_potential_J'][1],rows['two-way']['phase_potential_J'][1],rtol=1e-12,atol=0)
        assert np.linalg.norm(fields['frozen']['phase']-fields['two-way']['phase'])>1e-10
        assert np.max(abs(fields['none']['mechanical_chemical_potential']))==0
        assert np.linalg.norm(fields['none']['phase']-fields['frozen']['phase'])>1e-10
        out=root/'initial_force'
        run(out,regularized=True,plastic_evolution=True,duration_s=.00025,driving_mode='frozen')
        with np.load(out/'final_fields.npz') as f:np.testing.assert_array_equal(f['mechanical_chemical_potential'],fields['frozen']['mechanical_chemical_potential'])
        report={'passed':True,'checks':['default two-way result matches saved benchmark','fixed and two-way forces share the first phase update','later feedback changes phase evolution','fixed force stays unchanged','no-force field is zero','control driving potentials decrease and mass is conserved']}
    Path('new/verification_results/driving_controls.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS: mechanical driving controls')


if __name__=='__main__':main()
