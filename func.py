"""Input, numerical helpers and regular-grid validation."""
import gzip
import math
from pathlib import Path
import numpy as np

RY_EV = 13.6057  # Target Igor reader's exact conversion factor.
IGOR_BOHR = 0.5291


def open_input(filename, mode='rt'):
    """Open a plain or gzip-compressed calculation file for reading."""
    path = Path(filename)
    if path.suffix == '.gz':
        return gzip.open(path, mode)
    return path.open(mode)


def numbers(text):
    values = np.asarray([float(x.replace('D', 'E').replace('d', 'e'))
                         for x in text.split()], dtype=float)
    if not np.isfinite(values).all():
        raise ValueError('Nonfinite numeric input.')
    return values.tolist()


def dot(a, b):
    return float(np.dot(a, b))


def combine(frac, basis):
    return (np.asarray(frac, dtype=float) @ np.asarray(basis, dtype=float)).tolist()


def mesh_order(points, energies, direct):
    # direct=A/a, coordinates=k/(2*pi/a): their dot product is fractional k.
    point_array = np.asarray(points, dtype=float)
    energy_array = np.asarray(energies, dtype=float)
    if point_array.ndim != 2 or point_array.shape[1] != 3 or len(point_array) == 0:
        raise ValueError('Expected a nonempty Nx3 k-point array.')
    if energy_array.ndim != 2 or len(energy_array) != len(point_array) or energy_array.shape[1] == 0:
        raise ValueError('Expected one nonempty energy row per k-point.')
    if not np.isfinite(point_array).all() or not np.isfinite(energy_array).all():
        raise ValueError('Nonfinite k-point or energy input.')
    fractional = point_array @ np.asarray(direct, dtype=float).T
    dims=[]
    for axis in range(3):
        vals=sorted(p[axis]%1 for p in fractional)
        unique=[]
        for v in vals:
            if abs(v-1)<1e-6 or abs(v)<1e-6: v=0.
            if not any(abs(v-u)<1e-6 for u in unique): unique.append(v)
        n=len(unique)
        if not 1<=n<=99 or any(abs(v*n-round(v*n))>1e-5 for v in unique):
            raise ValueError('Not an unshifted regular mesh with 1..99 points per axis.')
        dims.append(n)
    table={}
    for frac,row in zip(fractional,energies):
        scaled=[f*n for f,n in zip(frac,dims)]
        if any(abs(v-round(v))>1e-5 for v in scaled):
            raise ValueError('Off-grid k-point.')
        key=tuple(round(v)%n for v,n in zip(scaled,dims))
        if key in table:
            raise ValueError('Duplicate periodic k-point; do not supply a band path as a mesh.')
        table[key]=row
    if len(table)!=math.prod(dims):
        raise ValueError(f'Incomplete mesh: {len(table)} of {math.prod(dims)} points. Export full mesh energies from FPLO.')
    nx,ny,nz=dims
    return dims,[((i/nx,j/ny,k/nz),table[i,j,k])
                 for k in range(nz) for j in range(ny) for i in range(nx)]


def ordered_mesh(points, energies, divisions, expand_inversion=False):
    if len(divisions) != 3 or any(int(n) != n or not 1 <= n <= 99 for n in divisions):
        raise ValueError('BND dimensions must be integers in 1..99 (two digits per axis).')
    if not points or len(energies) != len(points):
        raise ValueError('K-point and energy row counts must match and be nonzero.')
    result = {}
    nbands = len(energies[0])
    if not nbands:
        raise ValueError('No bands found.')
    for point, bands in zip(points, energies):
        if len(point) != 3 or not all(math.isfinite(x) for x in point):
            raise ValueError('Invalid k-point.')
        if len(bands) != nbands or not all(math.isfinite(x) for x in bands):
            raise ValueError('Invalid or inconsistent energy rows.')
        scaled = [x*n for x, n in zip(point, divisions)]
        if any(abs(x-round(x)) > 1e-5 for x in scaled):
            raise ValueError('Shifted mesh detected: this reader requires points at integer/N coordinates.')
        key = tuple(round(x) % n for x, n in zip(scaled, divisions))
        if key in result:
            raise ValueError(f'Duplicate periodic grid point {key}.')
        result[key] = bands
    if expand_inversion:
        for key, bands in list(result.items()):
            partner = tuple((-i) % n for i, n in zip(key, divisions))
            if partner in result:
                if any(abs(a-b) > 1e-5 for a,b in zip(bands,result[partner])):
                    raise ValueError('Present k/-k partners have inconsistent energies; refusing expansion.')
            else:
                result[partner] = bands[:]
    if len(result) != math.prod(divisions):
        raise ValueError(f'Mesh contains {len(result)} of {math.prod(divisions)} required points. '
                         'Only full meshes or supported k/-k reduction can be exported; '
                         'general symmetry-reduced meshes are not yet supported.')
    nx, ny, nz = divisions
    return [( (ix/nx, iy/ny, iz/nz), result[ix, iy, iz])
            for iz in range(nz) for iy in range(ny) for ix in range(nx)]
