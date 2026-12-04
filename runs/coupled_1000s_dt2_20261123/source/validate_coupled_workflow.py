"""End-to-end CLI, adaptive updates, visual exports and partial-run recovery."""
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import zipfile
import numpy as np
ROOT=Path(__file__).resolve().parents[1]


def main():
    with TemporaryDirectory(prefix='coupled-workflow-') as temp:
        root=Path(temp)
        base=[sys.executable,str(ROOT/'run_model.py'),'coupled','--duration-s','.01','--max-dt-s','.005','--save-interval-s','.002']
        normal=root/'complete';partial=root/'partial'
        result=subprocess.run(base+['--output',str(normal)],cwd=ROOT,capture_output=True,text=True)
        assert result.returncode==0,result.stderr
        summary=json.loads((normal/'summary.json').read_text());assert summary['completed'] and summary['final_time_s']==.01
        rows=np.genfromtxt(normal/'energy_history.csv',delimiter=',',names=True)
        assert np.max(np.diff(rows['time_s']))>2*np.min(np.diff(rows['time_s']))
        assert np.all(np.diff(rows['total_benchmark_energy_J'])+rows['step_plastic_dissipation_J'][1:]<=1e-12*abs(rows['total_benchmark_energy_J'][0]))
        assert max(abs(rows['relative_mass_drift']))<1e-10
        phase=json.loads((normal/'phase_playback.json').read_text());assert phase['frames'][0]['time_s']==0 and phase['frames'][-1]['time_s']==.01
        assert len(phase['frames'])<len(rows)
        assert 'data.phase' in (normal/'evolution.html').read_text()
        assert json.loads((normal/'status.json').read_text())['status']=='completed'
        result=subprocess.run(base+['--max-steps','2','--output',str(partial)],cwd=ROOT,capture_output=True,text=True)
        assert result.returncode!=0
        assert json.loads((partial/'status.json').read_text())['status']=='failed'
        assert 0<json.loads((partial/'progress.json').read_text())['time_s']<.01
        assert not (partial/'summary.json').exists()
        with zipfile.ZipFile(partial/'analysis.zip') as z:assert 'failure.log' in z.namelist() and 'energy_history.csv' in z.namelist()
        protected=(normal/'summary.json').read_bytes()
        result=subprocess.run(base+['--output',str(normal)],cwd=ROOT,capture_output=True,text=True)
        assert result.returncode!=0 and (normal/'summary.json').read_bytes()==protected
        report={'passed':True,'checks':['CLI completes with adaptive growth and energy/dissipation balance','mass conservation','saved phase playback includes initial/final frames','step cap retains partial diagnostics and returns failure','existing output protected'],'complete':summary}
    (ROOT/'new/verification_results/coupled_workflow.json').write_text(json.dumps(report,indent=2)+'\n')
    print('PASS: coupled workflow, visual exports and partial-run recovery')


if __name__=='__main__':main()
