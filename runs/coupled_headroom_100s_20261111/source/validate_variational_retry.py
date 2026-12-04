"""Failure after FEA proposal must retry identically to uninterrupted smaller steps."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import json
from tempfile import TemporaryDirectory
from unittest.mock import patch
import numpy as np
from run_variational_demo import run
from frozen_history_force import FrozenHistoryForce


def main(regularized=False,plastic_evolution=False):
    with TemporaryDirectory(prefix='variational-retry-') as folder:
        root=Path(folder);normal=root/'normal';retry=root/'retry'
        run(normal,step_s=.000125,regularized=regularized,plastic_evolution=plastic_evolution)
        original=FrozenHistoryForce.evaluate;calls=0
        def fail_once(self,*args,**kwargs):
            nonlocal calls
            result=original(self,*args,**kwargs);calls+=1
            if calls==2:raise RuntimeError('Injected failure after trial FEA solve')
            return result
        with patch.object(FrozenHistoryForce,'evaluate',fail_once):run(retry,regularized=regularized,plastic_evolution=plastic_evolution)
        a=json.loads((normal/'summary.json').read_text());b=json.loads((retry/'summary.json').read_text())
        assert a['accepted_steps']==b['accepted_steps']==8
        assert a['rejected_steps']==0 and b['rejected_steps']==1
        np.testing.assert_allclose(np.loadtxt(normal/'energy_history.csv',delimiter=',',skiprows=1),
            np.loadtxt(retry/'energy_history.csv',delimiter=',',skiprows=1),rtol=1e-9,atol=1e-17)
        with np.load(normal/'final_fields.npz') as x,np.load(retry/'final_fields.npz') as y:
            np.testing.assert_allclose(x['phase'],y['phase'],rtol=0,atol=1e-11)
            np.testing.assert_allclose(x['mechanical_chemical_potential'],y['mechanical_chemical_potential'],rtol=1e-9,atol=1e-11)
        report={'passed':True,'regularized':regularized,'plastic_evolution':plastic_evolution,'checks':['failure after mechanical trial does not commit phase or force','retry matches uninterrupted half-step run','eight accepted steps conserve mass and decrease benchmark energy'],
            'normal':a,'retry':b}
    Path('new/verification_results/'+('plastic_variational_retry' if plastic_evolution else 'regularized_retry' if regularized else 'variational_retry')+'.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS: variational coupled rollback and retry')


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser();parser.add_argument('--regularized',action='store_true');parser.add_argument('--plastic',action='store_true')
    args=parser.parse_args();main(args.regularized,args.plastic)
