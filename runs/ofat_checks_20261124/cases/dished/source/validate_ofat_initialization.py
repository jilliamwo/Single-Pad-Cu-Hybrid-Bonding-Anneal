"""Check actual case provenance, initial geometry/volume and completed-run gates."""
import json
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
from run_study import prepare,summarize
from dielectric_materials import DIELECTRICS


def validate(folder):
    folder=Path(folder);design=json.loads((folder/'design.json').read_text());records=[]
    for name,settings in prepare(design):
        case=folder/'cases'/name;record=summarize(case,name)
        config=json.loads((case/'config.json').read_text());metadata=json.loads((case/'research_metadata.json').read_text())
        m=metadata['mechanics'];stats=json.loads((case/'mechanics_initial_stats.json').read_text())
        for k in ('temperature_C','recess_nm','center_offset_nm','dielectric'):assert config[k]==settings[k],(name,k)
        for k,v in DIELECTRICS[config['dielectric']].items():assert m['dielectric_'+k]==v,(name,k)
        assert (m['Cu_E_Pa'],m['Cu_nu'],m['Cu_alpha_1_K'])==(129e9,.34,17e-6)
        a=config['center_offset_nm'];r=np.linspace(0,250,41);h=500-config['recess_nm']+a*(1-(r/250)**2)
        # Exact radial integral of the piecewise-linear reference graph.
        slope=np.diff(h)/np.diff(r);intercept=h[:-1]-slope*r[:-1]
        volume=2*np.pi*np.sum(slope*np.diff(r**3)/3+intercept*np.diff(r**2)/2)*1e-27
        assert abs(stats['Cu_volume_m3']/volume-1)<1e-10,(name,'volume',stats['Cu_volume_m3'],volume)
        assert stats['explicit_cu_occupancy']==bool(a),(name,'shaped initial mechanical map')
        graph=np.genfromtxt(case/'geometry_history.csv',delimiter=',',names=True);initial=graph[graph['time_s']==0]
        np.testing.assert_allclose(initial['reference_graph_z_nm'],h+500,rtol=0,atol=1e-9)
        record['initial_volume_relative_error']=stats['Cu_volume_m3']/volume-1;records.append(record)
    result={'passed':True,'cases':len(records),'maximum_mass_drift':max(r['maximum_mass_drift'] for r in records),'checks':['requested parameters propagated','fixed Cu constants','selected dielectric constants','exact piecewise-linear initial Cu volume','shaped reference graph before thermal loading','completed requested duration','finite contour','energy/dissipation and mass gates'],'metrics':records}
    (folder/'initialization_verification.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='metrics'},indent=2))

if __name__=='__main__':validate(sys.argv[1])
