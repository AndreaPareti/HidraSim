#!/usr/bin/env python3
"""Export timing and make 2D/3D event PNGs from one digitized ROOT output."""
import argparse
import html
import json
import math
import os
from pathlib import Path
import shutil
import subprocess

REPO = Path(__file__).resolve().parents[2]
C_MM_NS = 299.792458
DISPLAY_DISTANCE_MAX_MM = 2500.


def geometry_layout(geometry):
    nx, ny = geometry['n_modules_x'], geometry['n_modules_y']
    columns, rows = geometry['fibers_columns'], geometry['fibers_rows']
    radius, packing = geometry['tube_radius_mm'], geometry['packing_factor']
    width = (2*columns+1)*radius
    height = (rows-1)*packing*radius+4*packing*radius/3
    pitch_x, pitch_y = 2*radius*columns, packing*radius*rows
    if geometry['rotated_modules']:
        width, height = height, width
        pitch_x, pitch_y = pitch_y, pitch_x
    centres = {tower: (pitch_x*((nx-1)/2-slot % nx), pitch_y*(slot//nx-(ny-1)/2))
               for slot, tower in enumerate(geometry['module_map']) if tower >= 0}
    return centres, width, height


def beam_reference(metadata):
    """Use the final effective GPS commands, including nested macro history."""
    source_z, source_time, direction, position_type = None, 0., None, 'Point'
    lengths = {'mm': 1., 'cm': 10., 'm': 1000.}
    times = {'ns': 1., 'us': 1000., 'ms': 1.e6, 's': 1.e9}
    for command in metadata['commands_through_run_start']:
        parts = command.split('#', 1)[0].split()
        if not parts:
            continue
        key = parts[0]
        if key in ('/gps/pos/centre', '/gps/position'):
            source_z = float(parts[3])*lengths[parts[4]]
        elif key == '/gps/time':
            source_time = float(parts[1])*times[parts[2]]
        elif key == '/gps/direction':
            direction = [float(value) for value in parts[1:4]]
        elif key == '/gps/pos/type':
            position_type = parts[1]
    if source_z is None or direction is None:
        raise ValueError('embedded metadata needs GPS source position and direction')
    if (len(direction) != 3 or not all(math.isfinite(x) for x in direction)
            or abs(direction[0]) > 1.e-12 or abs(direction[1]) > 1.e-12 or direction[2] <= 0
            or position_type not in ('Point', 'Plane')):
        raise ValueError('apparent-depth displays require a global +Z point or transverse-plane beam')
    if not math.isfinite(source_z) or not math.isfinite(source_time):
        raise ValueError('nonfinite GPS source position/time')
    return source_z, source_time


def apparent_distance(channel, event, metadata, beam):
    """Invert an axial transport model and a primary-speed planar shower front.

    This is an apparent distance, not per-channel production truth. Shower and
    threshold delays remain uncorrected; estimates outside [0,L] are retained.
    """
    timing, geometry = metadata['timing'], metadata['geometry']
    if timing['propagation_model'] != 'axial_refractive_index':
        raise ValueError('3D depth requires the recorded axial_refractive_index propagation model')
    mass = {11: .51099895, 13: 105.6583755, 211: 139.57039}.get(abs(event['pdg']))
    kinetic = event['kinetic_energy_MeV']
    if mass is None or not math.isfinite(kinetic) or kinetic <= 0:
        raise ValueError('apparent depth supports positive-energy electron, pion and muon beams')
    beta = math.sqrt(kinetic*(kinetic+2*mass))/(kinetic+mass)
    rx = math.radians(-geometry['vertical_rotation_deg'])
    ry = math.radians(-geometry['horizontal_rotation_deg'])
    rzx, rzy, rzz = -math.sin(ry), math.cos(ry)*math.sin(rx), math.cos(ry)*math.cos(rx)
    index = timing['scintillation_refractive_index' if channel['type'] == 0 else 'cherenkov_refractive_index']
    if not math.isfinite(index) or index <= 1:
        raise ValueError('invalid recorded refractive index')
    source_z, source_time = beam
    reference = source_time+(rzx*channel['x']+rzy*channel['y']+rzz*geometry['module_length_mm']/2-source_z)/(beta*C_MM_NS)
    denominator = index/C_MM_NS-rzz/(beta*C_MM_NS)
    if abs(denominator) < 1.e-12:
        raise ValueError('singular apparent-distance model')
    value = (channel['toa']-reference)/denominator
    if not math.isfinite(value):
        raise ValueError('nonfinite apparent distance')
    return value


def selected_channels(channels, minimum, maximum):
    return [dict(row) for row in channels
            if isinstance(row.get('toa'), (int, float)) and math.isfinite(row['toa'])
            and minimum <= row['toa'] <= maximum and row['input'] > 0]


def root_runtime(explicit=None):
    environment = os.environ.copy()
    runtime = REPO/'build/digitization/root-runtime.json'
    if explicit:
        executable = shutil.which(explicit)
    elif runtime.is_file():
        settings = json.loads(runtime.read_text())
        executable = settings['root']
        environment['ROOTSYS'] = settings['prefix']
        environment['LD_LIBRARY_PATH'] = settings['library_dir']+os.pathsep+environment.get('LD_LIBRARY_PATH', '')
    else:
        executable = shutil.which('root')
    if not executable or not Path(executable).is_file():
        raise ValueError('ROOT executable unavailable; source sourcegeant.sh or supply --root')
    return executable, environment


def plot_events(document, output):
    os.environ.setdefault('MPLCONFIGDIR', str(output/'.mpl-cache'))
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import Normalize
    from matplotlib.lines import Line2D
    from matplotlib.patches import Rectangle
    from mpl_toolkits.mplot3d.art3d import Line3DCollection

    metadata = document['simulation']
    geometry = metadata['geometry']
    beam = beam_reference(metadata)
    centres, width, height = geometry_layout(geometry)
    length = geometry['module_length_mm']
    xmin = min(x for x, y in centres.values())-width/2
    xmax = max(x for x, y in centres.values())+width/2
    ymin = min(y for x, y in centres.values())-height/2
    ymax = max(y for x, y in centres.values())+height/2
    lower, upper = document['toa_min_ns'], document['toa_max_ns']
    norm = Normalize(lower, upper if upper > lower else lower+.01)
    cmap = plt.get_cmap('viridis')
    corners = [(d, x, y) for d in (0, min(length, DISPLAY_DISTANCE_MAX_MM))
               for x in (xmin, xmax) for y in (ymin, ymax)]
    edges = [[a, b] for i, a in enumerate(corners) for b in corners[i+1:]
             if sum(x != y for x, y in zip(a, b)) == 1]
    summaries = []
    pages = []
    legend = [Line2D([], [], ls='', marker='o', color='#425b70', label='SiPM fibres'),
              Line2D([], [], ls='', marker='s', color='#425b70', label='PMT tower centres')]
    legend_2d = legend+[Line2D([], [], ls='', marker='o', color='#999999',
                              label='Estimated distance > 2500 mm')]
    def signal_pe(row):
        value = row['input'] if row['readout'] == 1 else row.get('charge')
        return value if isinstance(value, (int, float)) and math.isfinite(value) else None
    attenuation = document.get('attenuation', {})
    def enabled(name):
        value = attenuation.get(name)
        return 'unknown' if value is None else 'on' if value else 'off'
    for event in document['events']:
        rows = selected_channels(event['channels'], lower, upper)
        for row in rows:
            row['distance'] = apparent_distance(row, event, metadata, beam)
        distances = [row['distance'] for row in rows]
        dmin, dmax = min([0., *distances]), max([length, *distances])
        pad = max(50., (dmax-dmin)*.04)
        title = f"EventID {event['event']} | PDG {event['pdg']} | {event['kinetic_energy_MeV']/1000:g} GeV | {lower:g} ≤ ToA ≤ {upper:g} ns"
        title += f"\nAttenuation: scintillation {enabled('scintillation')}, Cherenkov {enabled('cherenkov')}"
        fig, axes = plt.subplots(2, 2, figsize=(13, 9), constrained_layout=True)
        for signal, label in enumerate(('Scintillation', 'Cherenkov')):
            transverse, longitudinal = axes[signal]
            for tower, (x, y) in centres.items():
                transverse.add_patch(Rectangle((x-width/2, y-height/2), width, height,
                    fill=False, edgecolor='#a9b5bf' if tower in geometry['sipm_modules'] else '#d6dce1', linewidth=.55))
            for readout, marker in ((0, 'o'), (1, 's')):
                group = [row for row in rows if row['type'] == signal and row['readout'] == readout]
                for over_range in (False, True):
                    subset = [row for row in group if (row['distance'] > DISPLAY_DISTANCE_MAX_MM) == over_range]
                    if not subset:
                        continue
                    size = [10+12*math.log10(1+row['input']) for row in subset]
                    colour = dict(color='#999999') if over_range else dict(c=[row['toa'] for row in subset], cmap=cmap, norm=norm)
                    for ax, horizontal in ((transverse, 'x'), (longitudinal, 'distance')):
                        ax.scatter([row[horizontal] for row in subset], [row['y'] for row in subset],
                            s=size, marker=marker, alpha=.85, edgecolors='none', rasterized=True, **colour)
            transverse.set(xlim=(xmin-10, xmax+10), ylim=(ymin-10, ymax+10),
                           xlabel='Local X [mm]', ylabel='Local Y [mm]', title=label+' — transverse')
            transverse.set_aspect('equal')
            longitudinal.axvspan(0, length, color='#dbe8da', alpha=.4)
            longitudinal.set(xlim=(dmin-pad, dmax+pad), ylim=(ymin-10, ymax+10),
                xlabel='Apparent distance from readout [mm]', ylabel='Local Y [mm]', title=label+' — longitudinal')
            for ax in (transverse, longitudinal):
                ax.grid(alpha=.15)
                if not any(row['type'] == signal for row in rows):
                    ax.text(.5, .5, 'No channels in ToA window', ha='center', transform=ax.transAxes, color='gray')
        fig.suptitle(title, fontsize=14)
        fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), ax=axes.ravel().tolist(), label='Channel ToA [ns]', shrink=.8)
        fig.legend(handles=legend_2d, loc='outside lower center', ncol=3)
        path2d = f"event-{event['event']:04d}.png"
        fig.savefig(output/path2d, dpi=140);plt.close(fig)

        # Explicitly filter: Matplotlib's 3D axis limits alone do not clip points.
        rows_3d = [row for row in rows if 0 <= row['distance'] <= DISPLAY_DISTANCE_MAX_MM]
        charges = [signal_pe(row) for row in rows_3d]
        charges = [value for value in charges if value is not None]
        charge_min, charge_max = min([0., *charges]), max([0., *charges])
        charge_norm = Normalize(charge_min, charge_max if charge_max > charge_min else charge_min+1.)
        fig = plt.figure(figsize=(16, 7.5))
        fig.subplots_adjust(left=.025, right=.865, bottom=.16, top=.80, wspace=.28)
        for signal, label in enumerate(('Scintillation', 'Cherenkov')):
            ax = fig.add_subplot(1, 2, signal+1, projection='3d')
            ax.add_collection3d(Line3DCollection(edges, colors='#a9b5bf', linewidths=.6))
            for readout, marker in ((0, 'o'), (1, 's')):
                group = [row for row in rows_3d if row['type'] == signal and row['readout'] == readout]
                for measured in (True, False):
                    subset = [row for row in group if (signal_pe(row) is not None) == measured]
                    if not subset:
                        continue
                    colour = dict(c=[signal_pe(row) for row in subset], cmap=cmap, norm=charge_norm) if measured else dict(color='#999999')
                    ax.scatter([row['distance'] for row in subset], [row['x'] for row in subset], [row['y'] for row in subset],
                        s=[12+14*math.log10(1+row['input']) for row in subset],
                        marker=marker, alpha=.9, depthshade=False, **colour)
            ax.set(xlim=(0, DISPLAY_DISTANCE_MAX_MM), ylim=(xmin-10, xmax+10), zlim=(ymin-10, ymax+10), title=label,
                   xlabel='Apparent distance from readout [mm]', ylabel='Local X [mm]', zlabel='Local Y [mm]')
            ax.xaxis.labelpad = 12
            ax.yaxis.labelpad = 8
            ax.zaxis.labelpad = 8
            ax.set_box_aspect((3, 1.2, 1.2));ax.view_init(elev=24, azim=-65)
            if not any(row['type'] == signal for row in rows_3d):
                ax.text2D(.2, .5, 'No channels in ToA / distance window', transform=ax.transAxes, color='gray')
        fig.suptitle(title+'\nTiming-derived apparent depth; wireframe = physical calorimeter', fontsize=13, y=.98)
        colorbar_axis = fig.add_axes([.935, .25, .012, .40])
        fig.colorbar(plt.cm.ScalarMappable(norm=charge_norm, cmap=cmap), cax=colorbar_axis,
                     label='Signal [PE equivalents]')
        fig.legend(handles=legend, loc='lower center', bbox_to_anchor=(.5, .045), ncol=2)
        fig.text(.5, .02, 'Colour: SiPM waveform charge / PMT input PE (linear). 3D range: 0–2500 mm; estimates beyond 2500 mm are grey in 2D.',
                 ha='center', fontsize=9)
        path3d = f"event-3d-{event['event']:04d}.png"
        fig.savefig(output/path3d, dpi=140);plt.close(fig)
        outside = sum(row['distance'] < 0 or row['distance'] > length for row in rows)
        summaries.append({'event': event['event'], 'channels': len(rows), 'outside_fibre': outside,
                          'channels_over_2500_mm': sum(row['distance'] > DISPLAY_DISTANCE_MAX_MM for row in rows),
                          'channels_below_0_mm': sum(row['distance'] < 0 for row in rows),
                          'channels_2d': len(rows), 'channels_3d': len(rows_3d), '2d': path2d, '3d': path3d})
        pages.append(f'<h2>Event {event["event"]}: {len(rows)} channels in 2D; {len(rows_3d)} in 3D</h2><div class="pair">'
                     f'<a href="{path2d}"><img src="{path2d}"></a><a href="{path3d}"><img src="{path3d}"></a></div>')
        print(f"Event {event['event']}: {len(rows)} time-selected channels; {len(rows_3d)} in 3D range", flush=True)
    description = ('Only finite channel ToAs in the inclusive selected window are shown. '
        '2D views retain all time-selected channels, with estimates beyond 2500 mm greyed out. '
        '3D views show only estimates from 0 to 2500 mm; all estimates remain in the JSON export. '
        'Depth assumes an axial light path and a planar primary-speed shower front, with no shower or threshold-delay correction. '
        '2D colours otherwise show ToA; 3D colours show SiPM waveform charge and PMT input PE counts on a linear PE-equivalent scale shared by both panels of each event. '
        'SiPM channels without a finite measured charge are grey in 3D. '
        'Marker area grows with log(1 + total input PE); totals include all arrival times. '
        'PMTs use tower centres and pre-sensor cumulative timing, while SiPM ToA is the digitized threshold crossing.')
    (output/'index.html').write_text('<!doctype html><meta charset="utf-8"><title>HiDRa event displays</title>'
        '<style>body{font:16px system-ui;margin:2rem;color:#243442}.pair{display:flex}.pair a{width:50%}img{width:100%}</style>'
        f'<h1>HiDRa event displays — {lower:g}–{upper:g} ns</h1><p>{html.escape(description)}</p>'
        f'<p>Input: {html.escape(document["source_file"])}</p>'+''.join(pages))
    summary = {'input': document['source_file'], 'toa_min_ns': lower, 'toa_max_ns': upper,
               'distance_min_3d_mm': 0., 'distance_max_3d_mm': DISPLAY_DISTANCE_MAX_MM,
               'description': description, 'events': summaries}
    (output/'summary.json').write_text(json.dumps(summary, indent=2, allow_nan=False)+'\n')
    # Include the derived coordinates for transparent inspection/replotting.
    document['depth_model'] = description
    for event in document['events']:
        rows = selected_channels(event['channels'], lower, upper)
        for row in rows:row['distance'] = apparent_distance(row, event, metadata, beam)
        event['channels'] = rows
    (output/'timing-channels.json').write_text(json.dumps(document, indent=2, allow_nan=False)+'\n')
    return summary


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, required=True, help='one final digitized ROOT file')
    parser.add_argument('--output-dir', type=Path)
    parser.add_argument('--events', type=int, default=20, help='first N event IDs in sorted order; -1 for all')
    parser.add_argument('--toa-min', type=float, default=16.)
    parser.add_argument('--toa-max', type=float, default=24.)
    parser.add_argument('--root', help='override the ROOT executable')
    args = parser.parse_args(argv)
    if args.events != -1 and args.events <= 0:
        parser.error('--events must be positive or -1')
    if not math.isfinite(args.toa_min) or not math.isfinite(args.toa_max) or args.toa_min > args.toa_max:
        parser.error('ToA bounds must be finite and ordered')
    source = args.input.expanduser().resolve()
    if not source.is_file():parser.error(f'input does not exist: {source}')
    output = (args.output_dir or REPO/'analysis/event-displays'/source.stem/
              f'toa_{args.toa_min:g}_{args.toa_max:g}ns').expanduser().resolve()
    output.mkdir(parents=True, exist_ok=True)
    root, environment = root_runtime(args.root)
    macro = Path(__file__).with_name('ExportTiming.C')
    call = (f'ExportTiming({json.dumps(str(source))},{json.dumps(str(output/"timing-channels.json"))},'
            f'{args.events},{args.toa_min},{args.toa_max})')
    command = [root, '-l', '-b', '-q', '-e', f'#include {json.dumps(str(macro))}', '-e', call]
    with (output/'export.log').open('w') as stream:
        result = subprocess.run(command, env=environment, stdout=stream, stderr=subprocess.STDOUT)
    if result.returncode:raise RuntimeError(f'timing export failed; see {output/"export.log"}')
    document = json.loads((output/'timing-channels.json').read_text())
    if not document['events']:raise ValueError('input contains no events to display')
    plot_events(document, output)
    print(f'Displays: {output}', flush=True)


if __name__ == '__main__':
    try:
        main()
    except (ValueError, KeyError, OSError, RuntimeError) as error:
        raise SystemExit(str(error))
