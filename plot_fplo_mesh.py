"""Plot energies from +band_kp using periodic trilinear interpolation, without BND."""
import argparse
from itertools import product
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

# These helpers supply lattice/path GEOMETRY only, never plotted energies.
if __package__:
    from .func import open_input
    from .fplorun import read_lattice, native_paths
else:
    from func import open_input
    from fplorun import read_lattice, native_paths


def read_mesh(filename, direct):
    with open_input(filename) as stream:
        header = stream.readline().split()
        if len(header) != 9 or header[0] != '#':
            raise ValueError('Expected an FPLO band header with eight fields.')
        tag, ef, nk, unused, nb, channels, first, last = map(float, header[1:])
        coordinates = [list(map(float, line.lstrip()[1:].split()))
                       for line in stream if line.lstrip().startswith('#')]
    if channels != 1 or any(v != int(v) for v in (nk, nb, first, last)):
        raise ValueError('Expected a single-channel export with integer counts.')
    if last-first+1 != nb:
        raise ValueError('Band range and count disagree.')
    data = np.loadtxt(filename, comments='#', ndmin=2)
    cartesian = np.asarray(coordinates)
    if data.shape != (int(nk), int(nb)+1) or cartesian.shape != (int(nk), 3):
        raise ValueError('Header and data counts disagree.')
    if not np.isfinite(data).all() or not np.isfinite(cartesian).all():
        raise ValueError('Nonfinite mesh input.')
    # Coordinates are Cartesian in 2*pi/a; convert to reciprocal fractions.
    frac = np.mod(cartesian @ direct.T, 1.)
    frac[np.abs(frac-1) < 1e-6] = 0.
    frac[np.abs(frac) < 1e-6] = 0.
    dims = np.array([1+np.count_nonzero(np.diff(np.sort(frac[:, i])) > 1e-6)
                     for i in range(3)])
    scaled = frac*dims
    if np.max(np.abs(scaled-np.rint(scaled))) > 1e-5:
        raise ValueError('Expected an unshifted regular mesh.')
    indices = np.rint(scaled).astype(int) % dims
    if np.prod(dims) != nk or len(np.unique(indices, axis=0)) != nk:
        raise ValueError('Mesh is incomplete or contains duplicate periodic points.')
    # Independent indexing: grid[ix, iy, iz, band], without converter ordering.
    grid = np.empty((*dims, int(nb)))
    grid[tuple(indices.T)] = data[:, 1:]
    return grid, indices/dims, data[:, 1:], int(first), int(last)


def interpolate(grid, fractional):
    """Weighted average of eight surrounding mesh nodes, with periodic wrap."""
    dims = np.array(grid.shape[:3])
    pos = np.mod(fractional, 1.)*dims
    lower = np.floor(pos).astype(int)
    weight = pos-lower
    result = np.zeros((len(pos), grid.shape[-1]))
    for corner in product((0, 1), repeat=3):
        corner = np.array(corner)
        index = (lower+corner) % dims
        factor = np.prod(np.where(corner, weight, 1-weight), axis=1)
        result += factor[:, None]*grid[tuple(index.T)]
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('band', type=Path, help='Full-mesh +band_kp (all energy data come from this file)')
    p.add_argument('--out', type=Path, required=True, help='FPLO log with lattice vectors')
    p.add_argument('--start', nargs=3, type=float, help='Segment start in fractional reciprocal coordinates')
    p.add_argument('--end', nargs=3, type=float, help='Segment end in fractional reciprocal coordinates')
    p.add_argument('--labels', nargs=2, default=('start', 'end'))
    p.add_argument('--raw-only', action='store_true', help='Only exact on-segment mesh nodes; requires --start/--end')
    p.add_argument('--points', type=Path, help='Native labels; default +points beside mesh')
    p.add_argument('--path-band', type=Path, help='Native path GEOMETRY; default +band beside mesh')
    p.add_argument('--bands', nargs=2, type=int, metavar=('FIRST', 'LAST'))
    p.add_argument('--samples', type=int, default=401, help='Plot samples per segment, not new calculated k-points')
    p.add_argument('--ylim', nargs=2, type=float, default=(-2, 2))
    p.add_argument('--output', type=Path, default=Path('fplo_mesh_bands.png'))
    p.add_argument('--show', action='store_true')
    args = p.parse_args()
    try:
        if (args.start is None) != (args.end is None):
            raise ValueError('Specify both --start and --end, or neither.')
        if args.raw_only and args.start is None:
            raise ValueError('--raw-only requires --start and --end.')
        if args.samples < 2 or args.ylim[0] >= args.ylim[1]:
            raise ValueError('Need at least two samples and increasing energy limits.')
        _, direct, reciprocal = read_lattice(args.out)
        grid, nodes, raw, first, last = read_mesh(args.band, direct)
        lo, hi = args.bands or (first, last)
        if not first <= lo <= hi <= last:
            raise ValueError(f'Available bands: {first} through {last}.')
        grid, raw = grid[..., lo-first:hi-first+1], raw[:, lo-first:hi-first+1]
        if args.start is not None:
            # This mode never reads +band or +points.
            paths = [[(*args.start, args.labels[0]), (*args.end, args.labels[1])]]
        else:
            paths = native_paths(args.points or args.band.with_name('+points'),
                                 args.path_band or args.band.with_name('+band'), direct)
        fig, ax = plt.subplots(figsize=(11, 6), layout='constrained')
        distance, ticks, labels = 0., [], []
        for path in paths:
            if ticks:
                labels[-1] += '|'+path[0][3]
            else:
                ticks.append(0.); labels.append(path[0][3])
            for a, b in zip(path, path[1:]):
                start, end = np.array(a[:3]), np.array(b[:3])
                delta = end-start
                length = np.linalg.norm(delta @ reciprocal)
                if length < 1e-12:
                    raise ValueError('Zero-length path segment.')
                t = np.linspace(0, 1, args.samples)
                if not args.raw_only:
                    ax.plot(distance+t*length, interpolate(grid, start+t[:, None]*delta),
                            color='tab:blue', linewidth=.8)
                if args.start is not None:
                    # Show untouched mesh eigenvalues on this segment in the
                    # canonical reciprocal cell, to distinguish data from interpolation.
                    u = (nodes-start) @ delta / np.dot(delta, delta)
                    on_line = (np.max(np.abs(nodes-start-u[:, None]*delta), axis=1) < 1e-6)
                    on_line &= (u >= -1e-6) & (u <= 1+1e-6)
                    selected = np.flatnonzero(on_line)
                    selected = selected[np.argsort(u[selected])]
                    if args.raw_only and len(selected) < 2:
                        raise ValueError('Fewer than two exact mesh points on this segment in the [0,1) cell.')
                    ax.plot(distance+u[selected]*length, raw[selected],
                            'k.-' if args.raw_only else 'k.', linewidth=.6, markersize=3)
                    print(f'{np.count_nonzero(on_line)} raw mesh points lie on this segment in the [0,1) cell.')
                distance += length
                ticks.append(distance); labels.append(b[3])
        ax.set_xticks(ticks, labels)
        ax.grid(axis='x', color='0.8', linewidth=.6)
        ax.axhline(0, color='black', linewidth=.8)
        ax.set(xlim=(0, distance), ylim=args.ylim, xlabel='Path distance (2π/a)',
               ylabel=r'$E-E_F$ (eV)', title=f'FPLO +band_kp mesh: bands {lo}–{hi}')
        fig.savefig(args.output, dpi=180)
        print(f'Saved {args.output.resolve()}; mesh {grid.shape[:3]}.')
        print('Raw mesh points joined by straight lines; no 3D interpolation.' if args.raw_only else
              'Blue: periodic trilinear interpolation. Black dots, if shown: raw mesh energies.')
        print('No BND, Igor, energy shifting, or path-file eigenvalues used.')
        if args.show:
            plt.show()
        plt.close(fig)
    except (ValueError, OSError, EOFError) as error:
        p.exit(2, f'FPLO mesh plotting failed: {error}\n')


if __name__ == '__main__':
    main()
