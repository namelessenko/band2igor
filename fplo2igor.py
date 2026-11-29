"""Independent FPLO parser/converter; shares only generic helpers and BND output."""
import numpy as np

if __package__:
    from .fplorun import FploRun
    from .func import mesh_order, RY_EV
    from .bnd import write_bnd
else:
    from fplorun import FploRun
    from func import mesh_order, RY_EV
    from bnd import write_bnd


class Fplo2Igor(FploRun):
    def __init__(self, out, band, *, energy_reference='relative', **kwargs):
        if energy_reference not in ('relative', 'absolute'):
            raise ValueError('energy_reference must be relative or absolute.')
        super().__init__(out, band, **kwargs)
        self.energy_reference = energy_reference
        self.divisions, mesh = mesh_order(self.kpoints, self.eigenvalues, self.direct)
        self.fractional_grid = np.asarray([point for point, _ in mesh])
        self.ordered_energies = np.asarray([bands for _, bands in mesh])

    def transformkpoints(self):
        return self.fractional_grid @ self.reciprocal

    def bandstransform(self):
        offset = self.efermi if self.energy_reference == 'absolute' else 0.
        return (self.ordered_energies-offset)/RY_EV

    def writefile(self, name):
        """Write ALL path vertices in one BND; report connections across gaps."""
        report = {k: v for k, v in self.metadata.items() if k != 'distances'}
        report.update(source_format='FPLO',
                      input_points=len(self.kpoints), energy_reference=self.energy_reference,
                      path_energies_checked=self.check_path_energies,
                      path_lattice_checked=self.sources['path_out'] is not None,
                      sources=self.sources)
        offset = self.efermi if self.energy_reference == 'absolute' else 0.
        return write_bnd(name, self.lattice, self.direct, self.reciprocal, self.divisions,
                         self.fractional_grid, self.ordered_energies-offset, self.paths, report)
