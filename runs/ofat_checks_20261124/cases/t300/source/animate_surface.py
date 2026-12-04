"""Animate saved phi=0.5 contours without rerunning the simulation."""
import argparse
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation,PillowWriter


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run',type=Path,help='Individual case directory with surface_history.csv')
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--max-frames',type=int,default=101,help='Limit movie size; keep initial and final frames')
    args=parser.parse_args()
    if args.max_frames<2:raise ValueError('At least two frames required')
    if args.output.exists():raise ValueError('Choose a new animation filename')
    data=np.genfromtxt(args.run/'surface_history.csv',delimiter=',',names=True)
    times=np.unique(data['time_s'])
    if len(times)>args.max_frames:times=times[np.linspace(0,len(times)-1,args.max_frames,dtype=int)]
    profiles=[data[data['time_s']==t] for t in times]
    history=np.genfromtxt(args.run/'time_history.csv',delimiter=',',names=True)
    first=np.atleast_1d(history)[0]
    reference=first['center_z_phase_nm']-first['center_relative_to_dielectric_edge_nm']
    radii=profiles[0]['r_nm'];initial=profiles[0]['z_phase_nm']
    for profile in profiles:np.testing.assert_array_equal(profile['r_nm'],radii)
    heights=np.array([p['z_phase_nm'] for p in profiles])
    if not np.all(np.isfinite(heights)):raise ValueError('Cannot animate missing surface points')
    fig,axes=plt.subplots(1,2,figsize=(10,4.5))
    axes[0].plot(radii,initial-reference,'--',color='gray',label='Initial contour')
    axes[0].axhline(0,color='black',linewidth=.8,label='Initial dielectric edge height')
    line,=axes[0].plot([],[],label='Current Cu contour',color='darkorange')
    change,=axes[1].plot([],[],color='royalblue')
    for ax,values in zip(axes,[heights-reference,heights-initial]):
        pad=max(.2,.12*np.ptp(values));ax.set_xlim(radii.min(),radii.max());ax.set_ylim(values.min()-pad,values.max()+pad);ax.set_xlabel('Reference radius (nm)');ax.grid(alpha=.2)
    axes[0].set_ylabel('Height relative to initial dielectric edge (nm)');axes[0].legend(fontsize=7)
    axes[1].set_ylabel('Change from initial contour (nm)')
    title=fig.suptitle('')
    fig.text(.5,.01,'Saved phase-field contour only; vertical scale exaggerated. Not a stress or bond-formation movie.',ha='center',fontsize=8)
    fig.tight_layout(rect=(0,.04,1,.92))
    def update(i):
        line.set_data(radii,heights[i]-reference);change.set_data(radii,heights[i]-initial)
        title.set_text(f'Anneal surface evolution — simulated time {times[i]:g} s')
        return line,change,title
    args.output.parent.mkdir(parents=True,exist_ok=True)
    FuncAnimation(fig,update,frames=len(times),interval=150,blit=False).save(args.output,writer=PillowWriter(fps=7))
    plt.close(fig);print(args.output)

if __name__=='__main__':main()
