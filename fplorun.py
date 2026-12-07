"""FPLO text parsing and calculation/path consistency checks.

Cartesian coordinates use FPLO units 2*pi/a. Energies remain in input eV.
"""
import re
from pathlib import Path

import numpy as np

if __package__:
    from .func import IGOR_BOHR, dot, numbers, open_input
    from .paths import read_paths
else:
    from func import IGOR_BOHR, dot, numbers, open_input
    from paths import read_paths


def read_lattice(filename):
    text = Path(filename).read_text()
    def triplet(label):
        matches = re.findall(re.escape(label)+r'\s*:\s*([^\n]+)', text)
        if not matches:
            raise ValueError(f'Missing lattice information: {label}')
        values = numbers(matches[-1])
        if len(values) != 3:
            raise ValueError(f'Expected 3 values for {label}')
        return values
    bohr = triplet('lattice constants [aB]')
    ang = triplet('lattice constants [Ang]')
    def matrix(title, prefix):
        blocks = re.findall(re.escape(title)+r'\s*\n((?:[^\n]*\n){3})', text)
        if not blocks:
            raise ValueError(f'Missing matrix {title}')
        rows=[]
        for i,line in enumerate(blocks[-1].splitlines(),1):
            match=re.fullmatch(r'\s*'+prefix+str(i)+r'\s*:\s*(.*)',line)
            if not match:
                raise ValueError(f'Unrecognized matrix row: {line}')
            row=numbers(match[1])
            if len(row)!=3:
                raise ValueError('Expected 3 matrix components.')
            rows.append(row)
        return rows
    direct = matrix('lattice vectors', 'a')
    reciprocal = matrix('reciprocal lattice vectors / 2*Pi','g')
    if min(bohr+ang)<=0:
        raise ValueError('Invalid lattice constants.')
    direct = np.asarray(direct, dtype=float)
    reciprocal = np.asarray(reciprocal, dtype=float)
    if not np.allclose(direct @ reciprocal.T, np.eye(3), rtol=0, atol=1e-7):
        raise ValueError('Direct and reciprocal matrices are inconsistent.')
    # Normalize to FPLO's conventional a, not the primitive-vector norm.
    return np.array([ang[0]/IGOR_BOHR, ang[1]/ang[0], ang[2]/ang[0]]), \
           direct/bohr[0], reciprocal*bohr[0]


def read_bands(filename):
    with open_input(filename) as stream:
        lines = [line.strip() for line in stream if line.strip()]
    if not lines: raise ValueError('Empty band file.')
    header=lines[0].split()
    if header[0]!='#' or len(header)!=9:
        raise ValueError('Unsupported FPLO band header; expected # plus 8 fields.')
    version,ef,nk,unused,nb,ns,first,last=numbers(' '.join(header[1:]))
    if any(v!=int(v) for v in (version,nk,nb,ns,first,last)):
        raise ValueError('Noninteger band header counts.')
    nk,nb,ns,first,last=map(int,(nk,nb,ns,first,last))
    if ns != 1:
        raise ValueError(f'FPLO export has {ns} energy channels; this converter supports single-channel FPLO files only.')
    if version not in (3,7) or min(nk,nb)<=0:
        raise ValueError('Supported FPLO header tags: 3 or 7, with positive point and band counts.')
    if last-first+1!=nb or len(lines)!=1+2*nk:
        raise ValueError('Band header and data counts disagree.')
    points=[]; energies=[]; distances=[]
    for i in range(nk):
        offset=1+2*i
        if not lines[offset].startswith('#'):
            raise ValueError('Missing coordinate comment before energies.')
        xyz=numbers(lines[offset][1:])
        if len(xyz)!=3:
            raise ValueError('Expected Cartesian k-point triplet.')
        points.append(xyz)
        row=numbers(lines[offset+1])
        if len(row)!=nb+1:
            raise ValueError('Energy row must contain path distance followed by all bands.')
        energies.append(row[1:])
        distances.append(row[0])
    return points,energies,dict(fermi_ev=ef,points=nk,bands=nb,spins=ns,
                               first_band=first,last_band=last,header_tag=int(version),distances=distances)


def read_kp(filename, band_points):
    lines=[s.strip() for s in Path(filename).read_text().splitlines() if s.strip()]
    if not lines: raise ValueError('Empty k-point file.')
    # First token is count. Coordinate convention is checked geometrically below.
    if int(lines[0].split()[0])!=len(band_points) or len(lines)!=len(band_points)+1:
        raise ValueError('=.kp point count differs from band export.')
    points=[numbers(line) for line in lines[1:]]
    for a,b in zip(points,band_points):
        if len(a)!=3 or max(abs(x-y) for x,y in zip(a,b))>1e-6:
            raise ValueError('=.kp coordinates/order differ from +band_kp; check matching files and units.')
    return points


def clean_label(label):
    label=label.strip().replace('$~G','Gamma').replace('$~','')
    label=re.sub(r'\$_([^$]+)\$\.?',r'_\1',label).replace('$','')
    if not label or any(c in label for c in "'\n\r") or not label.isascii():
        raise ValueError(f'Unsupported path label {label!r}')
    return label


def native_paths(points_file,path_band,direct):
    """+points stores distances, NOT 3D coordinates; obtain those from +band.
    Repeated distance at different coordinates marks a disconnected path.
    """
    xyz,energies,meta=read_bands(path_band)
    distances=meta['distances']
    if any(b<a-1e-7 for a,b in zip(distances,distances[1:])):
        raise ValueError('Path distances are not monotonic.')
    lines=[s.strip() for s in Path(points_file).read_text().splitlines() if s.strip()]
    if not lines or not lines[0].startswith('#'):
        raise ValueError('Invalid +points header.')
    count=int(lines[0][1:].strip())
    if len(lines)!=1+3*count: raise ValueError('+points record count mismatch.')
    paths=[[]]; used_breaks=set()
    for n in range(count):
        label_line,lo,hi=lines[1+3*n:4+3*n]
        match=re.fullmatch(r"#\s*'([^']*)'",label_line)
        if not match: raise ValueError('Invalid +points label record.')
        lower,upper=numbers(lo),numbers(hi)
        if len(lower)!=2 or len(upper)!=2 or abs(lower[0]-upper[0])>1e-8:
            raise ValueError('Invalid +points vertical marker.')
        candidates=[i for i,d in enumerate(distances) if abs(d-lower[0])<=6e-6]
        if not candidates: raise ValueError(f'No +band sample at marker {lower[0]}')
        distinct=[]
        for i in candidates:
            if not distinct or max(abs(a-b) for a,b in zip(xyz[i],xyz[distinct[-1]]))>1e-6:
                distinct.append(i)
        labels=[clean_label(x) for x in match[1].split('|')]
        if len(distinct)!=len(labels) or len(labels) not in (1,2):
            raise ValueError(f'Ambiguous path marker {match[1]!r}: labels and coordinates disagree.')
        for j,(label,i) in enumerate(zip(labels,distinct)):
            if j: paths.append([]); used_breaks.add(i)
            paths[-1].append((*[dot(xyz[i],row) for row in direct],label))
    if abs(float(numbers(lines[2])[0])-distances[0])>6e-6 or abs(numbers(lines[-1])[0]-distances[-1])>6e-6:
        raise ValueError('+points must cover both ends of +band.')
    for i in range(1,len(xyz)):
        if abs(distances[i]-distances[i-1])<1e-7 and max(abs(a-b) for a,b in zip(xyz[i],xyz[i-1]))>1e-6:
            if i not in used_breaks: raise ValueError('Unlabelled discontinuity in +band.')
    if any(len(path)<2 for path in paths): raise ValueError('Each continuous path needs two vertices.')
    return paths


class FploRun:
    """Read a full-grid FPLO export and its plotting path, independently of VASP.

    Native path: points='+points', path_band='+band'.
    Alternative path: path='KPOINTS' in this cell's reciprocal basis.
    """

    def __init__(self, out, band, *, kp=None, points=None, path_band=None,
                 path_out=None, path=None, check_path_energies=False):
        if (points is None) == (path is None):
            raise ValueError('Specify exactly one of points (+points) or path (KPOINTS).')
        if points is not None and path_band is None:
            raise ValueError('Native +points requires the matching path_band (+band).')
        if path is not None and (path_band is not None or path_out is not None):
            raise ValueError('path_band and path_out are only used with native +points.')
        if check_path_energies and points is None:
            raise ValueError('Energy comparisons require a native +points/+band path.')
        self.check_path_energies = check_path_energies
        self.sources = {name: str(Path(value).resolve()) if value is not None else None
                        for name, value in dict(out=out, band=band, kp=kp, path=path,
                                                points=points, path_band=path_band,
                                                path_out=path_out).items()}
        self.lattice, self.direct, self.reciprocal = read_lattice(out)
        coordinates, energies, self.metadata = read_bands(band)
        if kp is not None:
            coordinates = read_kp(kp, coordinates)
        self.kpoints = np.asarray(coordinates, dtype=float)
        self.eigenvalues = np.asarray(energies, dtype=float)
        if points is not None:
            self._validate_path_geometry(path_out)
            # Path geometry may be reused from a calculation with the same lattice.
            self.paths = native_paths(points, path_band, self.direct)
            if check_path_energies:
                self._validate_path_energies(path_band)
        else:
            self.paths = read_paths(path)

    @property
    def efermi(self):
        """Fermi energy reported in the FPLO band header, in eV."""
        return self.metadata['fermi_ev']

    def _validate_path_geometry(self, path_out):
        if path_out is not None:
            other = read_lattice(path_out)
            if any(not np.allclose(a, b, rtol=0, atol=1e-7)
                   for a, b in zip((self.lattice, self.direct, self.reciprocal), other)):
                raise ValueError('Grid and path logs have different lattices.')

    def _validate_path_energies(self, path_band):
        """Optional diagnostic for exports from the same electronic calculation."""
        xyz, energies, meta = read_bands(path_band)
        if abs(self.efermi - meta['fermi_ev']) > 1e-5:
            raise ValueError('Grid and path Fermi energies differ; supply matching calculations.')
        start = self.metadata['first_band'] - meta['first_band']
        stop = start + self.metadata['bands']
        if start < 0 or stop > meta['bands']:
            raise ValueError('Path band range must include exported grid bands for validation.')
        checks = 0
        for point, row in zip(xyz, energies):
            matches = np.flatnonzero(np.max(np.abs(self.kpoints - point), axis=1) < 1e-6)
            for index in matches:
                if not np.allclose(row[start:stop], self.eigenvalues[index], rtol=0, atol=1e-4):
                    raise ValueError('Grid and path energies disagree at a shared k-point.')
                checks += 1
        if checks == 0:
            raise ValueError('No shared grid/path coordinate for consistency validation.')
