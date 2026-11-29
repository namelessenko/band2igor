"""Shared output for the unchanged Yaresko LoadBNDFile / MakeSpagetti reader."""
import json
from pathlib import Path
import numpy as np

if __package__:
    from .func import RY_EV
    from .paths import join_paths
else:
    from func import RY_EV
    from paths import join_paths


def write_bnd(filename, lattice, direct, reciprocal, divisions, fractional,
              energies_ev, paths, metadata):
    """Matrices: direct=A/a, reciprocal=a*inv(A).T (NO 2*pi).

    fractional and energies_ev must already be ordered x fastest.
    Energies are E-EF in eV. BND stores Rydbergs and a zero Fermi reference.
    """
    target = Path(filename)
    direct, reciprocal = np.asarray(direct), np.asarray(reciprocal)
    lattice = np.asarray(lattice)
    fractional, energies = np.asarray(fractional), np.asarray(energies_ev)
    dims = np.asarray(divisions)
    if (dims.shape != (3,) or not np.isfinite(dims).all()
            or np.any(dims != np.rint(dims)) or np.any(dims < 1) or np.any(dims > 99)):
        raise ValueError('BND grid dimensions must be integers in 1..99.')
    nx, ny, nz = map(int, dims)
    count = nx*ny*nz
    if (direct.shape != (3, 3) or reciprocal.shape != (3, 3)
            or not np.isfinite(direct).all() or not np.isfinite(reciprocal).all()
            or not np.allclose(direct @ reciprocal.T, np.eye(3), rtol=0, atol=1e-7)):
        raise ValueError('Invalid or inconsistent lattice matrices.')
    if lattice.shape != (3,) or not np.isfinite(lattice).all() or np.any(lattice <= 0):
        raise ValueError('Invalid lattice constants.')
    if (fractional.shape != (count, 3) or energies.ndim != 2
            or energies.shape[0] != count or energies.shape[1] == 0
            or not np.isfinite(fractional).all() or not np.isfinite(energies).all()):
        raise ValueError('Invalid full-grid coordinates or energies.')
    z, y, x = np.indices((nz, ny, nx))
    expected = np.column_stack((x.ravel()/nx, y.ravel()/ny, z.ravel()/nz))
    if not np.allclose(fractional, expected, rtol=0, atol=1e-8):
        raise ValueError('BND grid must be ordered with x fastest, then y, then z.')
    vertices, connectors = join_paths(paths)
    for p in vertices:
        if (len(p) != 4 or not np.isfinite(p[:3]).all() or not isinstance(p[3], str)
                or not p[3] or not p[3].isascii() or any(c in p[3] for c in "'\r\n")):
            raise ValueError('Invalid path coordinate or label; use ASCII labels.')
    # Refuse accidental replacement of a source file by either output artifact.
    sources = metadata.get('sources', {})
    destinations = (target.resolve(), Path(str(target)+'.json').resolve())
    if any(Path(p).resolve() in destinations for p in sources.values() if p):
        raise ValueError('Output must not overwrite an input file.')
    coordinates = fractional @ reciprocal
    path_cartesian = np.asarray([p[:3] for p in vertices]) @ reciprocal
    report = dict(metadata)
    report.update(output=str(target.resolve()), mesh=[nx, ny, nz], points=count,
                  bands=energies.shape[1], point_index_base=0,
                  energy_units='eV relative to EF (BND stores Ry with EF=0)',
                  path=[p[3] for p in vertices],
                  path_components=[[p[3] for p in part] for part in paths],
                  added_connections=connectors,
                  path_mode='all vertices in one continuous Igor path')
    def fmt(values):
        return '  '.join(f'{v:.12g}' for v in values)
    with target.open('w', encoding='ascii', newline='\n') as out:
        out.write(fmt(lattice)+"  'ST +'\n")
        out.write(f'{len(vertices)}  0  {count}  {nx:02d}{ny:02d}{nz:02d}  '
                  f'{energies.shape[1]}  1  0  0  0  0\n')
        for xyz, vertex in zip(path_cartesian, vertices):
            out.write(fmt(xyz)+f"  '{vertex[3]}'\n")
        out.write('1 / nopused\n')
        for i in range(4):
            out.write(' '.join(str(int(i == 0 and j == 0)) for j in range(16))+'\n')
        for vector in np.vstack((direct, 2*np.pi*reciprocal)):
            out.write(fmt(vector)+'\n')
        # Igor checks the marker after EVERY line, including coordinate lines.
        # Markers 0..N-1 allow the last energy row to load before EOF stops it.
        for index, (point, bands) in enumerate(zip(coordinates, energies)):
            out.write(fmt(point)+f'  /{index}\n')
            out.write(fmt(bands/RY_EV)+'\n')
    Path(str(target)+'.json').write_text(json.dumps(report, indent=2)+'\n')
    return report
