"""Labelled reciprocal paths and the legacy reader's continuous-path convention."""
from pathlib import Path
import numpy as np


def read_paths(filename):
    """Read paired line-mode endpoints; preserve disconnected components."""
    lines = Path(filename).read_text().splitlines()
    if (len(lines) < 4 or not lines[2].strip().lower().startswith('l')
            or not lines[3].strip().lower().startswith(('r', 'f'))):
        raise ValueError('Path must be labelled reciprocal line-mode KPOINTS.')
    endpoints = []
    for line in lines[4:]:
        if not line.strip():
            continue
        fields = line.replace('!', ' ').split()
        if len(fields) < 4:
            raise ValueError('Every path endpoint needs a label: 0 0 0 ! Gamma')
        endpoints.append((*map(float, fields[:3]), fields[3].strip("'")))
    if not endpoints or len(endpoints) % 2:
        raise ValueError('Path endpoints must form pairs.')
    paths = []
    for start, end in zip(endpoints[::2], endpoints[1::2]):
        if paths and np.allclose(start[:3], paths[-1][-1][:3], rtol=0, atol=1e-8):
            paths[-1].append(end)
        else:
            paths.append([start, end])
    return paths


def join_paths(paths):
    """One ordered vertex list; record each added connection explicitly.

    The unchanged Igor MakeSpagetti joins every adjacent vertex. Its BND
    header cannot encode disconnected components or a zero-width path break.
    """
    vertices, connectors = [], []
    for component in paths:
        if len(component) < 2:
            raise ValueError('Each path component needs at least two vertices.')
        if vertices:
            connectors.append(dict(from_label=vertices[-1][3], to_label=component[0][3],
                                   from_vertex=len(vertices)-1, to_vertex=len(vertices)))
        vertices.extend(component)
    if not vertices:
        raise ValueError('A plotting path is required.')
    return vertices, connectors
