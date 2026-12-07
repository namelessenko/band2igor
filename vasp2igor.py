"""VASP conversion, following Vasp2Igor(Vasprun) and writefile()."""
import math
from pathlib import Path

import numpy as np

if __package__:
    from .bnd import write_bnd
    from .func import RY_EV, ordered_mesh
    from .paths import read_paths
    from .vasprun import Vasprun
else:
    from bnd import write_bnd
    from func import RY_EV, ordered_mesh
    from paths import read_paths
    from vasprun import Vasprun


class Vasp2Igor(Vasprun):
    def __init__(self, vaspfile, kpoints=None):
        super().__init__(vaspfile)
        reduced = len(self.kpoints) != math.prod(self.divisions)
        p = self.parameters
        can_expand = (reduced and p['ISYM'] in ('0', '1', '2', '3')
                      and p['ISPIN'] == '1' and p['LSORBIT'] == 'F'
                      and p['LNONCOLLINEAR'] == 'F')
        mesh = ordered_mesh(self.kpoints.tolist(), self.eigenvalues.tolist(), self.divisions,
                            expand_inversion=can_expand)
        self.fractional_grid = np.asarray([point for point, _ in mesh])
        self.ordered_energies = np.asarray([bands for _, bands in mesh])
        self.metadata['inversion_expanded'] = bool(can_expand)
        self.path_file = (Path(kpoints) if kpoints is not None else
                          Path(vaspfile).resolve().with_name('KPOINTS'))
        if not self.path_file.is_file():
            raise FileNotFoundError(f'Path KPOINTS not found: {self.path_file}. Use --path KPOINTS.path.')
        self.paths = read_paths(self.path_file)
        self.sources['path'] = str(self.path_file.resolve())

    def transformkpoints(self):
        return self.fractional_grid @ self.reciprocal

    def bandstransform(self):
        return (self.ordered_energies-self.efermi)/RY_EV

    def writefile(self, name):
        return write_bnd(name, self.lattice, self.direct, self.reciprocal, self.divisions,
                         self.fractional_grid, self.ordered_energies-self.efermi, self.paths,
                         dict(self.metadata, sources=self.sources))
