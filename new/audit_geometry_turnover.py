"""Measure saved reference-graph turnover; no mechanics or phase solves."""
import argparse,json
from pathlib import Path
import numpy as np
from conservative_occupancy import graph_volume


def positive_change(r,delta):
    # Split at zero crossings; integrate r*positive(linear height change) exactly.
    cross=np.flatnonzero(delta[:-1]*delta[1:]<0)
    zeros=r[cross]-delta[cross]*(r[cross+1]-r[cross])/(delta[cross+1]-delta[cross])
    x=np.sort(np.r_[r,zeros]);y=np.maximum(np.interp(x,r,delta),0)
    return graph_volume(x,y,0)


def refill_initial_volume(r,previous,current,initial):
    """Gain below the initial graph, exact for piecewise-linear input graphs.

    This is geometric refilling of previously vacated initial volume. It does
    not imply transport or activation of a plastic internal variable.
    """
    knots=[np.asarray(r)]
    for delta in (previous-initial,current-initial,current-previous):
        cross=np.flatnonzero(delta[:-1]*delta[1:]<0)
        knots.append(r[cross]-delta[cross]*(r[cross+1]-r[cross])/(delta[cross+1]-delta[cross]))
    x=np.unique(np.concatenate(knots))
    p=np.interp(x,r,previous);c=np.interp(x,r,current);h=np.interp(x,r,initial)
    return graph_volume(x,np.maximum(np.minimum(c,h)-np.minimum(p,h),0),0)


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('run',type=Path)
    args=parser.parse_args();records=json.loads((args.run/'coupling_history.json').read_text())
    if not records:raise ValueError('No updated mechanics history')
    r=np.asarray(records[0]['mechanics_surface']['r_reference_dimless'])
    initial=np.full(len(r),1.993);previous=initial.copy()
    baseline=records[0]['previous_reference_Cu_volume_without_2pi']
    np.testing.assert_allclose(graph_volume(r,initial,1),baseline,rtol=1e-10,atol=0)
    rows=[]
    for record in records:
        graph=record['mechanics_surface'];np.testing.assert_array_equal(graph['r_reference_dimless'],r)
        current=np.asarray(graph['z_reference_dimless']);delta=current-previous
        gain=positive_change(r,delta);loss=positive_change(r,-delta)
        np.testing.assert_allclose(gain-loss,graph_volume(r,current,1)-graph_volume(r,previous,1),atol=1e-15,rtol=1e-8)
        refill=refill_initial_volume(r,previous,current,initial)
        rows.append([record['time_s'],gain/baseline,loss/baseline,refill/baseline]);previous=current
    report={'source':str(args.run),'updates':len(rows),
        'cumulative_graph_gain_relative_to_initial_Cu_volume':float(np.sum(np.array(rows)[:,1])),
        'cumulative_graph_loss_relative_to_initial_Cu_volume':float(np.sum(np.array(rows)[:,2])),
        'cumulative_refill_below_initial_graph_relative':float(np.sum(np.array(rows)[:,3])),
        'first_refill_time_above_roundoff_s':next((row[0] for row in rows if row[3]>1e-12),None),
        'refill_events_above_roundoff':sum(row[3]>1e-12 for row in rows),
        'refill_event_threshold_relative_volume':1e-12,
        'final_graph_gain_vs_initial_relative':positive_change(r,previous-initial)/baseline,
        'final_graph_loss_vs_initial_relative':positive_change(r,initial-previous)/baseline,
        'scope':'Reference graph changes and refill of previously vacated initial volume, not unique atoms, local plasticity, cell-history dilution, or plastic dissipation. Intermediate quadrature history was not saved; its transfer/loading decomposition cannot be reconstructed.'}
    (args.run/'geometry_turnover.json').write_text(json.dumps(report,indent=2)+'\n')
    np.savetxt(args.run/'geometry_turnover.csv',rows,delimiter=',',header='time_s,gained_graph_volume_fraction,lost_graph_volume_fraction,refilled_initial_volume_fraction',comments='')
    print(json.dumps(report,indent=2))

if __name__=='__main__':main()
