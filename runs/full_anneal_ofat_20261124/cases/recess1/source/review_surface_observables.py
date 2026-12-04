"""Compare saved phase contours with the mechanics reference graph; no simulation."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def review(folder, requested_time, output):
    folder, output = Path(folder), Path(output)
    phase = np.genfromtxt(folder / 'phase_contour_history.csv', delimiter=',', names=True)
    graph = np.genfromtxt(folder / 'geometry_history.csv', delimiter=',', names=True)
    geometry = json.loads((folder / 'geometry.json').read_text())
    times = np.unique(phase['time_s'])
    time = times[np.argmin(abs(times - requested_time))]
    initial, current = phase[phase['time_s'] == times[0]], phase[phase['time_s'] == time]
    diagnostic = graph[graph['time_s'] == time]
    if not len(diagnostic):
        raise ValueError('No mechanics graph at the selected phase output time')
    base = geometry['base_thickness_nm']
    nominal = base + geometry['pad_height_nm'] - geometry['recess_nm']
    z0, z = initial['z_phase_nm'] + base, current['z_phase_nm'] + base
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), constrained_layout=True)
    axes[0].axhline(nominal, color='0.5', ls=':', label='Original recessed Cu top')
    axes[0].plot(initial['r_nm'], z0, label='Thermally initialized phase contour')
    axes[0].plot(current['r_nm'], z, label=f'Phase contour at {time:.3f} s')
    axes[0].set(ylabel='Global z (nm)', title='Phase surface: φ = 0.5')
    axes[1].axhline(0, color='0.5', ls=':')
    axes[1].plot(current['r_nm'], current['change_from_initial_nm'], label='Contour change since thermal initialization')
    axes[1].plot(diagnostic['r_nm'], diagnostic['change_nm'], ls='--', label='Mass-equivalent mechanics graph change')
    axes[1].set(ylabel='Change (nm)', title='Two different observables')
    for ax in axes:
        ax.set_xlabel('Radius (nm)'); ax.legend(fontsize=8); ax.grid(alpha=.2)
    fig.suptitle('Saved model predictions — not experimental validation')
    output.mkdir(parents=True, exist_ok=True)
    fig.savefig(output / 'surface_observables.png', dpi=180)
    plt.close(fig)
    metrics = dict(source=str(folder.resolve()), time_s=float(time),
                   nominal_top_nm=nominal, initial_center_contour_nm=float(z0[0]),
                   current_center_contour_nm=float(z[0]),
                   center_above_nominal_nm=float(z[0]-nominal),
                   center_change_since_thermal_initialization_nm=float(z[0]-z0[0]),
                   peak_radius_nm=float(current['r_nm'][np.argmax(z)]),
                   reference_graph_center_nm=float(diagnostic['reference_graph_z_nm'][0]))
    (output / 'surface_observables.json').write_text(json.dumps(metrics, indent=2)+'\n')
    return metrics


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder')
    parser.add_argument('--time-s', type=float, required=True)
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    print(json.dumps(review(args.folder, args.time_s, args.output), indent=2))
