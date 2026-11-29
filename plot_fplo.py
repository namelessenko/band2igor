"""Plot a native FPLO +band path directly: no BND conversion or interpolation."""
import argparse
from pathlib import Path
import re

import numpy as np
import matplotlib.pyplot as plt


def read_band(filename):
    with Path(filename).open() as stream:
        header = stream.readline().split()
    if len(header) != 9 or header[0] != '#':
        raise ValueError('Expected an FPLO +band header with eight numeric fields.')
    tag, ef, nk, unused, nb, channels, first, last = map(float, header[1:])
    if channels != 1:
        raise ValueError('This simple plotter supports single-channel files only.')
    if any(v != int(v) for v in (nk, nb, first, last)) or last-first+1 != nb:
        raise ValueError('Invalid point or band counts in header.')
    # Coordinate lines start with # and are skipped. Each remaining row is
    # path distance, band 1 energy, band 2 energy, ... (already E-EF in eV).
    data = np.loadtxt(filename, comments='#', ndmin=2)
    if data.shape != (int(nk), int(nb)+1) or not np.isfinite(data).all():
        raise ValueError('Header and energy rows disagree, or data are nonfinite.')
    x = data[:, 0]
    if len(x) < 2 or np.any(np.diff(x) < -1e-7) or x[-1] <= x[0]:
        raise ValueError('Use the path file +band, not the 3D mesh +band_kp.')
    return x, data[:, 1:], int(first), int(last), ef


def read_ticks(filename):
    lines = [line.strip() for line in Path(filename).read_text().splitlines() if line.strip()]
    count = int(lines[0].lstrip('#').strip())
    if len(lines) != 1+3*count:
        raise ValueError('Invalid +points marker count.')
    positions, labels = [], []
    for i in range(count):
        label = lines[1+3*i].lstrip('#').strip().strip("'").strip()
        label = label.replace('$~G', 'Gamma').replace('$~', '')
        label = re.sub(r'\$_([^$]+)\$\.?', r'_\1', label).replace('$', '')
        positions.append(float(lines[2+3*i].split()[0]))
        labels.append(label)
    return positions, labels


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('band', type=Path, help='Native FPLO path file +band')
    parser.add_argument('--points', type=Path, help='Defaults to +points beside +band, if present')
    parser.add_argument('--bands', type=int, nargs=2, metavar=('FIRST', 'LAST'), help='Inclusive FPLO band numbers')
    parser.add_argument('--ylim', type=float, nargs=2, default=(-2, 2), metavar=('MIN', 'MAX'))
    parser.add_argument('--output', type=Path, default=Path('fplo_bands.png'))
    parser.add_argument('--show', action='store_true', help='Also open an interactive plot window')
    args = parser.parse_args()
    try:
        x, energies, first, last, ef = read_band(args.band)
        lo, hi = args.bands or (first, last)
        if not first <= lo <= hi <= last:
            raise ValueError(f'Available bands: {first} through {last}.')
        if args.ylim[0] >= args.ylim[1]:
            raise ValueError('Energy minimum must be below maximum.')
        points = args.points or args.band.with_name('+points')
        ticks = read_ticks(points) if args.points or points.is_file() else None
        if ticks and (min(ticks[0]) < x[0]-1e-5 or max(ticks[0]) > x[-1]+1e-5):
            raise ValueError('+points markers lie outside the +band path.')
        fig, ax = plt.subplots(figsize=(11, 6), layout='constrained')
        # Repeated path distances mark breaks: never draw a bridge between them.
        for indices in np.split(np.arange(len(x)), np.flatnonzero(np.diff(x) <= 1e-8)+1):
            ax.plot(x[indices], energies[indices, lo-first:hi-first+1],
                    color='tab:blue', linewidth=.8, marker='.', markersize=2)
        if ticks:
            ax.set_xticks(*ticks)
            ax.grid(axis='x', color='0.8', linewidth=.6)
        ax.axhline(0, color='black', linewidth=.8)
        ax.set(xlim=(x[0], x[-1]), ylim=args.ylim, ylabel=r'$E-E_F$ (eV)',
               xlabel='FPLO path distance', title=f'Direct FPLO +band: bands {lo}–{hi}')
        fig.savefig(args.output, dpi=180)
        print(f'Saved {args.output.resolve()}; {len(x)} path samples; header EF = {ef} eV.')
        print('Dots are raw eigenvalues; lines only connect adjacent samples. No interpolation or EF subtraction.')
        if args.show:
            plt.show()
        plt.close(fig)
    except (ValueError, OSError) as error:
        parser.exit(2, f'FPLO plotting failed: {error}\n')


if __name__ == '__main__':
    main()
