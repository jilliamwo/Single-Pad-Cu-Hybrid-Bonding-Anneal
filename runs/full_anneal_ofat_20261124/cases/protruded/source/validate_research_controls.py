"""Verify parameter propagation and zero-mobility behavior without calibration."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from tempfile import TemporaryDirectory
import json
import numpy as np
from run_variational_demo import run
from run_study import prepare


def main():
    with TemporaryDirectory(prefix='research-controls-') as tmp:
        out=Path(tmp)/'zero'
        run(out,regularized=True,plastic_evolution=True,temperature_C=300.,reference_C=22.,
            diffusivity_factor=0.,wall_energy_J_m2=-.5)
        config=json.loads((out/'config.json').read_text());meta=json.loads((out/'research_metadata.json').read_text())
        assert config['temperature_C']==meta['temperature_C']==meta['mechanics']['temperature_C']==300
        assert config['wall_energy_J_m2']==-.5 and meta['kinetic_rate_per_s']==0
        visual=json.loads((out/'phase_playback.json').read_text())
        np.testing.assert_allclose(visual['frames'][-1]['phi'],visual['frames'][0]['phi'],rtol=0,atol=1e-10)
        assert (out/'mechanics_final.xdmf').exists() and (out/'phase_contour_history.csv').exists()
        assert not np.allclose(np.loadtxt(out/'initial_thermomechanical_surface.csv',delimiter=',',skiprows=1)[:,1],0)
    bad={'cases':[{'name':'bad','parameters':{'pad_radius_nm':300}}]}
    try:prepare(bad)
    except ValueError:pass
    else:raise AssertionError('Unsupported geometry parameter silently accepted')
    report={'passed':True,'checks':['300 C reaches phase config and native mechanics metadata','wall energy override recorded','zero diffusion gives zero kinetic coefficient and unchanged phase despite thermal deformation','mechanical and contour exports exist','unsupported geometry sweep rejected']}
    Path('new/verification_results/research_controls.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS: research controls')


if __name__=='__main__':main()
