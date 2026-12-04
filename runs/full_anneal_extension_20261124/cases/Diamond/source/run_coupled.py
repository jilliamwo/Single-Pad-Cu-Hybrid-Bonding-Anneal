#!/usr/bin/env python3
"""Run the small-mesh, isothermal two-way plastic FEA/phase model."""
import argparse
import json
from pathlib import Path
import sys
import traceback
from run_model import write_json


def add_arguments(parser):
    parser.add_argument('--output',required=True,help='New output directory')
    parser.add_argument('--duration-s',type=float,default=1.)
    parser.add_argument('--dt-s',type=float,default=.00025,help='Initial step; grows after successful updates')
    parser.add_argument('--max-dt-s',type=float,default=.5)
    parser.add_argument('--save-interval-s',type=float,default=.05)
    parser.add_argument('--max-steps',type=int,default=10000)
    parser.add_argument('--half-width-nm',type=float,default=.2)
    parser.add_argument('--headroom-nm',type=float,default=50.,help='Empty mechanics space above dielectric; four coarse rows')
    parser.add_argument('--driving-mode',choices=['two-way','frozen','none'],default='two-way',help='Feedback, fixed initial force, or no mechanical phase force; all retain diagnostic FEA')
    parser.add_argument('--phase-nr',type=int,default=30,help='Phase radial cells; mechanics mesh stays small')
    parser.add_argument('--phase-nz',type=int,default=66,help='Phase vertical cells')
    parser.add_argument('--surface-layers',type=int,default=40,help='Place this many vertical rows in phase z=450–550 nm; 0 keeps uniform mesh')
    parser.add_argument('--phase-diagonal',choices=['crossed','right'],default='crossed',help='Symmetric triangles suppress artificial radial transport; right reproduces historical runs')
    parser.add_argument('--temperature-c',dest='temperature_C',type=float,default=250.)
    parser.add_argument('--reference-c',dest='reference_C',type=float,default=22.)
    parser.add_argument('--diffusivity-factor',type=float,default=.1)
    parser.add_argument('--wall-energy',dest='wall_energy_J_m2',type=float,default=-.651,help='gamma_wall_void minus gamma_wall_Cu in J/m²; negative favors edge recession. Default inherited from legacy Cu/Ta-TaN assumption; Cu surface energy stays 1.7 J/m²')
    parser.add_argument('--recess-nm',type=float,default=3.5,help='Initial recess, 0–20 nm; zero recess needs sufficient headroom')
    parser.add_argument('--center-offset-nm',type=float,default=0.,help='Initial center minus rim height; parabolic reference surface, fixed rim')
    parser.add_argument('--dielectric',choices=['SiO2','SiCOH','SiCN','PolyimideA','PolyimideB','BCB','Diamond'],default='SiO2',help='Constant elastic dielectric inputs from the archived material comparison; Cu and Ta/TaN wall inputs stay fixed')
    parser.add_argument('--energy-normalization',choices=['physical_v1','legacy_half_energy'],default='physical_v1',help='Correct physical phase/FEA balance, or reproduce archived half-energy runs')
    parser.add_argument('--fixed-dt',action='store_true',help='Disable step growth; rejected steps can still be reduced')


def run(args):
    out=Path(args.output).resolve()
    if out.exists() and any(out.iterdir()):raise ValueError(f'Refusing to overwrite nonempty directory: {out}')
    # The solver owns directory creation, validation and the source snapshot.
    from run_variational_demo import run as simulate
    from run_feedback_pilot import archive
    code=0
    try:
        simulate(out,step_s=args.dt_s,duration_s=args.duration_s,max_dt_s=args.max_dt_s,
                 save_interval_s=args.save_interval_s,max_steps=args.max_steps,
                 regularized=True,plastic_evolution=True,half_width_nm=args.half_width_nm,
                 adaptive=not args.fixed_dt,headroom_nm=args.headroom_nm,driving_mode=args.driving_mode,phase_nr=args.phase_nr,phase_nz=args.phase_nz,surface_layers=args.surface_layers,temperature_C=args.temperature_C,reference_C=args.reference_C,
                 diffusivity_factor=args.diffusivity_factor,wall_energy_J_m2=args.wall_energy_J_m2,recess_nm=args.recess_nm,energy_normalization=args.energy_normalization,phase_diagonal=args.phase_diagonal,dielectric=args.dielectric,center_offset_nm=args.center_offset_nm)
        write_json(out/'status.json',{'status':'completed'})
    except (Exception,KeyboardInterrupt) as error:
        if not out.exists():raise
        code=1
        details=traceback.format_exc();print(details,file=sys.stderr)
        (out/'failure.log').write_text(details)
        write_json(out/'status.json',{'status':'interrupted' if isinstance(error,KeyboardInterrupt) else 'failed','error':str(error)})
    if (out/'geometry_history.csv').exists():
        from coupled_viewer import build
        build(out)
    if out.exists():print(f'Analysis: {archive(out)}\nPlayback: {out / "evolution.html"}')
    return code


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);add_arguments(parser)
    try:sys.exit(run(parser.parse_args()))
    except Exception as error:print(f'Error: {error}',file=sys.stderr);sys.exit(1)
