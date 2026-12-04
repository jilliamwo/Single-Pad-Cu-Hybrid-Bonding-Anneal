"""Measure apparent wall angles from saved phase contours, without rerunning FEA.

Angles fitted over finite windows are diagnostics, not equilibrium validation.
"""
import argparse
import csv
import json
from pathlib import Path
import numpy as np


def measure(folder, widths=(10.,20.,40.)):
    folder=Path(folder)
    config=json.loads((folder/'config.json').read_text())
    geometry=json.loads((folder/'geometry.json').read_text())
    data=np.atleast_1d(np.genfromtxt(folder/'phase_contour_history.csv',delimiter=',',names=True))
    radius=geometry['pad_radius_nm'];base=geometry['base_thickness_nm']
    target=float(np.degrees(np.arccos(config['wall_energy_J_m2']/1.7)))
    if any(not np.isfinite(w) or w<=0 or w>radius for w in widths):
        raise ValueError('Fit widths must be positive and no greater than pad radius')
    rows=[]
    for time in np.unique(data['time_s']):
        profile=data[data['time_s']==time];profile=np.sort(profile,order='r_nm')
        r,z=profile['r_nm'],profile['z_phase_nm']
        if not np.all(np.isfinite(z)) or len(r)<3 or np.any(np.diff(r)<=0):
            raise ValueError('Contour must have finite heights and distinct increasing radii')
        if not np.isclose(r[0],0) or not np.isclose(r[-1],radius):
            raise ValueError('Contour must span the complete pad radius')
        for width in widths:
            mask=r>=radius-width
            if mask.sum()<3:raise ValueError('At least three contour samples required per fit')
            slope,intercept=np.polyfit(r[mask]-radius,z[mask],1)
            fit=slope*(r[mask]-radius)+intercept
            angle=90-float(np.degrees(np.arctan(slope)))
            rows.append(dict(time_s=float(time),fit_width_nm=width,apparent_angle_deg=angle,
                             target_Young_angle_deg=target,angle_minus_target_deg=angle-target,
                             fit_rms_nm=float(np.sqrt(np.mean((fit-z[mask])**2))),
                             contour_sample_count=int(mask.sum()),center_global_z_nm=float(z[0]+base),
                             peak_radius_nm=float(r[np.argmax(z)]),edge_global_z_nm=float(z[-1]+base)))
    return rows


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder');parser.add_argument('--output',required=True)
    args=parser.parse_args();out=Path(args.output)
    if out.exists():raise ValueError('Choose a new output file')
    rows=measure(args.folder);out.parent.mkdir(parents=True,exist_ok=True)
    with out.open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    print(json.dumps(rows[-3:],indent=2))


if __name__=='__main__':main()
