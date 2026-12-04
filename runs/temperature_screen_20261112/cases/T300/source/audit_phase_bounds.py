"""Integrate final saved P1 phase excursions exactly on cut triangles; no solve."""
import argparse,json
from pathlib import Path
import numpy as np
from audit_column_mass_transfer import read_saved_phase
from conservative_occupancy import clip_polygon


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('run',type=Path)
    args=parser.parse_args();coords,cells,snapshots=read_saved_phase(args.run)
    phi=snapshots[-1][1];triangles=coords[cells];values=phi[cells]
    bary=np.array([[2/3,1/6,1/6],[1/6,2/3,1/6],[1/6,1/6,2/3]])
    def integrate(polygon,coef):
        total=0.
        for i in range(1,len(polygon)-1):
            t=polygon[[0,i,i+1]];v=t[1]-t[0];w=t[2]-t[0]
            area=.5*abs(v[0]*w[1]-v[1]*w[0]);q=bary@t
            total+=area*np.mean(q[:,0]*(coef[0]+q@coef[1:]))
        return total
    negative=excess=0.
    candidates=np.flatnonzero((values.min(axis=1)<0)|(values.max(axis=1)>1))
    for cell in candidates:
        triangle=triangles[cell];coef=np.linalg.solve(np.column_stack((np.ones(3),triangle)),values[cell])
        if values[cell].min()<0:
            polygon=clip_polygon(triangle,coef[1],coef[2],-coef[0]);negative-=integrate(polygon,coef)
        if values[cell].max()>1:
            shifted=coef.copy();shifted[0]-=1
            polygon=clip_polygon(triangle,-coef[1],-coef[2],coef[0]-1);excess+=integrate(polygon,shifted)
    v=triangles[:,1]-triangles[:,0];w=triangles[:,2]-triangles[:,0]
    area=.5*np.abs(v[:,0]*w[:,1]-v[:,1]*w[:,0]);r=triangles[:,:,0]
    mass=float(np.sum(area/12*(values.sum(axis=1)*r.sum(axis=1)+(values*r).sum(axis=1))))
    report={'time_s':snapshots[-1][0],'phi_min':float(phi.min()),'phi_max':float(phi.max()),
        'negative_phase_content_without_2pi':float(negative),'above_one_excess_without_2pi':float(excess),
        'sum_excursions_relative_to_phase_mass':float((negative+excess)/mass),
        'mass_change_if_clipped_relative':float((negative-excess)/mass),
        'interpretation':'Exact final P1 excursion integrals; no clipping applied. Small global content does not bound local interface or mechanics errors.'}
    (args.run/'phase_bounds_audit.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))

if __name__=='__main__':main()
