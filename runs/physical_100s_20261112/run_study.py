#!/usr/bin/env python3
"""Run explicit coupled research cases without modifying calibrated defaults."""
import argparse
import csv
import json
from pathlib import Path
import re
import shutil
import sys
from run_model import write_json
from run_coupled import add_arguments,run as run_case

PHYSICAL={'recess_nm','temperature_C','diffusivity_factor','wall_energy_J_m2'}
COMMON={'energy_normalization','duration_s','dt_s','max_dt_s','save_interval_s','max_steps','half_width_nm','headroom_nm',
        'driving_mode','fixed_dt','phase_nr','phase_nz','surface_layers','reference_C'}|PHYSICAL


def prepare(design):
    if set(design)-{'description','common','cases'}:raise ValueError('Unknown design keys')
    if not design.get('cases'):raise ValueError('Study needs explicit cases')
    parser=argparse.ArgumentParser();add_arguments(parser)
    base=vars(parser.parse_args(['--output','unused']))
    common=design.get('common',{})
    if set(common)-COMMON:raise ValueError('Unsupported common controls: '+str(set(common)-COMMON))
    base.update(common);cases=[];names=set()
    for case in design['cases']:
        if set(case)!={'name','parameters'}:raise ValueError('Each case needs name and parameters only')
        name=case['name']
        if not isinstance(name,str) or not re.fullmatch('[a-zA-Z0-9_-]+',name) or name in names:raise ValueError('Case names must be unique safe directory names')
        names.add(name)
        if set(case['parameters'])-PHYSICAL:raise ValueError('Case sweeps support recess, temperature, diffusion factor and wall energy only')
        settings={**base,**case['parameters']}
        # Validate physical controls before starting any simulation.
        from model_config import ModelConfig
        ModelConfig(energy_normalization=settings['energy_normalization'],recess_nm=settings['recess_nm'],temperature_C=settings['temperature_C'],reference_C=settings['reference_C'],
            diffusivity_factor=settings['diffusivity_factor'],wall_energy_J_m2=settings['wall_energy_J_m2'],
            phase_nr=settings['phase_nr'],phase_nz=settings['phase_nz'],duration_s=settings['duration_s'],
            dt_s=settings['dt_s'],min_dt_s=settings['dt_s']/64,max_dt_s=settings['max_dt_s'],save_interval_s=settings['save_interval_s']).validate()
        if not isinstance(settings['surface_layers'],int) or not 0<=settings['surface_layers']<settings['phase_nz']:raise ValueError('Invalid surface row allocation')
        if settings['driving_mode'] not in ('two-way','frozen','none'):raise ValueError('Invalid driving mode')
        cases.append((name,settings))
    return cases


def summarize(folder,name):
    import numpy as np
    folder=Path(folder);summary=json.loads((folder/'summary.json').read_text());config=json.loads((folder/'config.json').read_text());metadata=json.loads((folder/'research_metadata.json').read_text())
    if not summary['completed'] or abs(summary['final_time_s']-config['duration_s'])>1e-10:raise ValueError('Incomplete case')
    graph=np.atleast_1d(np.genfromtxt(folder/'geometry_history.csv',delimiter=',',names=True));graph=graph[graph['time_s']==summary['final_time_s']]
    contour=np.atleast_1d(np.genfromtxt(folder/'phase_contour_history.csv',delimiter=',',names=True));last=contour[contour['time_s']==summary['final_time_s']]
    if not np.all(np.isfinite(last['z_phase_nm'])):raise ValueError('Incomplete phase contour; do not report a bulge')
    return {'case':name,'energy_normalization':config.get('energy_normalization','legacy_half_energy'),'recess_nm':config.get('recess_nm',3.5),'temperature_C':config['temperature_C'],'diffusivity_factor':config['diffusivity_factor'],
        'wall_energy_J_m2':config['wall_energy_J_m2'],'duration_s':summary['final_time_s'],
        'kinetic_rate_per_s':metadata['kinetic_rate_per_s'],'initial_center_thermomechanical_uz_nm':metadata['initial_center_uz_nm'],
        'initial_max_thermomechanical_uz_nm':metadata['initial_max_uz_nm'],
        'final_phase_contour_center_z_nm':float(last['z_phase_nm'][0]),'final_phase_contour_max_z_nm':float(max(last['z_phase_nm'])),
        'phase_contour_change_min_nm':float(min(last['change_from_initial_nm'])),'phase_contour_change_max_nm':float(max(last['change_from_initial_nm'])),
        'reference_graph_change_min_nm':float(min(graph['change_nm'])),'reference_graph_change_max_nm':float(max(graph['change_nm'])),
        'maximum_mass_drift':summary['max_absolute_mass_drift'],'accepted_steps':summary['accepted_steps'],'rejected_steps':summary['rejected_steps']}


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--design',required=True);parser.add_argument('--output',required=True);args=parser.parse_args()
    design=json.loads(Path(args.design).read_text());cases=prepare(design);out=Path(args.output).resolve()
    if out.exists() and any(out.iterdir()):raise ValueError(f'Refusing to overwrite nonempty directory: {out}')
    out.mkdir(parents=True,exist_ok=True);write_json(out/'design.json',design);shutil.copy2(__file__,out/'run_study.py')
    records=[];statuses=[]
    for name,settings in cases:
        folder=out/'cases'/name;settings['output']=str(folder);write_json(out/'status.json',{'status':'running','active_case':name,'cases':statuses})
        try:
            if run_case(argparse.Namespace(**settings)):raise RuntimeError('Case solver failed; inspect case status/log')
            records.append(summarize(folder,name));statuses.append({'case':name,'status':'completed'})
        except Exception as error:statuses.append({'case':name,'status':'failed','error':str(error)})
        if records:
            with (out/'summary.csv').open('w',newline='') as f:
                writer=csv.DictWriter(f,fieldnames=list(records[0]));writer.writeheader();writer.writerows(records)
        write_json(out/'results.json',{'cases':statuses,'metrics':records})
    complete=all(s['status']=='completed' for s in statuses)
    write_json(out/'status.json',{'status':'completed' if complete else 'failed','cases':statuses})
    from run_feedback_pilot import archive
    print(f'Study dataset: {out / "summary.csv"}\nAnalysis: {archive(out)}')
    return 0 if complete else 1


if __name__=='__main__':
    try:sys.exit(main())
    except Exception as error:print(f'Error: {error}',file=sys.stderr);sys.exit(1)
