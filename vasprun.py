"""Parse the final structure and eigenvalues from a regular-mesh vasprun.xml."""
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

if __package__:
    from .func import IGOR_BOHR, open_input
else:
    from func import IGOR_BOHR, open_input


class Vasprun:
    def __init__(self, vaspfile):
        with open_input(vaspfile, 'rb') as stream:
            root = ET.parse(stream).getroot()
        calculations = root.findall('calculation')
        if not calculations:
            raise ValueError('No VASP calculation found.')
        calc = calculations[-1]
        structure = root.find("structure[@name='finalpos']")
        if structure is None:
            structure = calc.find('structure')
        if structure is None:
            raise ValueError('No final structure found.')
        def vectors(parent, query):
            return np.asarray([list(map(float, row.text.split()))
                               for row in parent.findall(query)], dtype=float)
        self.basis = vectors(structure, "crystal/varray[@name='basis']/v")
        self.recbasis = vectors(structure, "crystal/varray[@name='rec_basis']/v")
        if (self.basis.shape != (3, 3) or self.recbasis.shape != (3, 3)
                or not np.allclose(self.basis @ self.recbasis.T, np.eye(3), rtol=0, atol=1e-7)):
            raise ValueError('Invalid VASP direct/reciprocal lattice matrices.')
        self.a, self.b, self.c = np.linalg.norm(self.basis, axis=1)
        self.lattice = np.array([self.a/IGOR_BOHR, self.b/self.a, self.c/self.a])
        self.direct = self.basis/self.a
        self.reciprocal = self.a*self.recbasis
        self.kpoints = vectors(root, "kpoints/varray[@name='kpointlist']/v")
        division = root.find("kpoints/generation/v[@name='divisions']")
        if division is None:
            raise ValueError('Missing mesh divisions: use regular-mesh XML, not line-mode XML.')
        self.divisions = list(map(int, division.text.split()))
        ef = calc.find("dos/i[@name='efermi']")
        if ef is None:
            raise ValueError('Final calculation has no named efermi value.')
        self.efermi = float(ef.text)
        if not np.isfinite(self.efermi):
            raise ValueError('Invalid Fermi energy.')
        channels = calc.findall('eigenvalues/array/set/set')
        if len(channels) != 1:
            raise ValueError(f'VASP XML has {len(channels)} energy channels; this converter supports single-channel VASP files only.')
        self.eigenvalues = np.asarray([
            [float(row.text.split()[0]) for row in kp.findall('r')]
            for kp in channels[0].findall('set')])
        self.parameters = {}
        for name in ('ISYM', 'ISPIN', 'LSORBIT', 'LNONCOLLINEAR', 'ICHARG', 'METAGGA', 'LHFCALC'):
            item = root.find(f"parameters//i[@name='{name}']")
            self.parameters[name] = item.text.strip() if item is not None and item.text else None
        if self.parameters['ISPIN'] == '2':
            raise ValueError('ISPIN=2 is unsupported. Supply a single-channel VASP calculation.')
        self.sources = {'xml': str(Path(vaspfile).resolve())}
        self.metadata = dict(source_format='VASP', fermi_ev=self.efermi,
                             spins=len(channels),
                             input_points=len(self.kpoints), parameters=self.parameters)
