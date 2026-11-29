"""Run: python -m unittest -v (inside this project). No external data required."""
from pathlib import Path
import gzip
import subprocess
import sys
import tempfile
import unittest
import numpy as np

if __package__:
    from .vasp2igor import Vasp2Igor
    from .fplo2igor import Fplo2Igor
    from .fplorun import read_bands
    from .func import ordered_mesh, mesh_order
    from .bnd import write_bnd
else:
    from vasp2igor import Vasp2Igor
    from fplo2igor import Fplo2Igor
    from fplorun import read_bands
    from func import ordered_mesh, mesh_order
    from bnd import write_bnd

ROOT = Path(__file__).resolve().parent
FPLO = ROOT/'test_data/fplo'


def legacy_load(filename):
    """Emulate the original Igor loop, including its per-line exit condition."""
    lines = Path(filename).read_text().splitlines()
    header = lines[1].split()
    npath, count, nbands = int(header[0]), int(header[2]), int(header[4])
    ef = float(header[1])
    energies = np.zeros((count, nbands))
    assigned = np.zeros(count, dtype=bool)
    index, marker = -1, 0
    for line in lines[npath+13:]:
        if not line:
            break
        if '/' in line:
            marker = int(line.split('/')[1])
            index += 1
        else:
            energies[index] = (np.asarray(list(map(float, line.split())))-ef)*13.6057
            assigned[index] = True
        if not marker < count:
            break
    return energies, assigned, lines


def xml_fixture(folder, reduced=False, magnetic=False):
    points = ['0 0 0', '.25 0 0', '.5 0 0']
    if not reduced:
        points.append('-.25 0 0')
    rows = [1, 2, 3] if reduced else [1, 2, 3, 2]
    def calc(offset, ef):
        channels = ''
        for channel in range(2 if magnetic else 1):
            channels += '<set>'+''.join(
                f'<set><r>{v+offset+channel} 1</r><r>{v+offset+channel+5} 0</r></set>'
                for v in rows)+'</set>'
        return f'<calculation><dos><i name="efermi">{ef}</i></dos><eigenvalues><array><set>{channels}</set></array></eigenvalues></calculation>'
    text = ('<modeling><parameters><i name="ISYM">0</i>'
            f'<i name="ISPIN">{2 if magnetic else 1}</i>'
            '<i name="LSORBIT">F</i><i name="LNONCOLLINEAR">F</i></parameters>'
            '<structure name="finalpos"><crystal><varray name="basis">'
            '<v>2 0 0</v><v>-1 2 0</v><v>0 0 4</v></varray>'
            '<varray name="rec_basis"><v>.5 .25 0</v><v>0 .5 0</v><v>0 0 .25</v></varray>'
            '</crystal></structure><kpoints><generation><v name="divisions">4 1 1</v></generation>'
            '<varray name="kpointlist">'+''.join(f'<v>{p}</v>' for p in points)+
            '</varray></kpoints>'+calc(50, 100)+calc(0, .5)+'</modeling>')
    xml = folder/'vasprun.xml'
    xml.write_text(text)
    (folder/'KPOINTS').write_text('path\n10\nLine-mode\nReciprocal\n0 0 0 ! G\n.5 0 0 ! X\n\n0 0 .5 ! A\n.5 0 .5 ! L\n')
    return xml


class ProjectTests(unittest.TestCase):
    def test_gzip_calculation_inputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            xml = xml_fixture(folder)
            packed = folder/'vasprun.xml.gz'
            packed.write_bytes(gzip.compress(xml.read_bytes()))
            np.testing.assert_array_equal(Vasp2Igor(packed).ordered_energies,
                                          Vasp2Igor(xml).ordered_energies)

            grid = FPLO/'+band_kp'
            packed = folder/'+band_kp.gz'
            packed.write_bytes(gzip.compress(grid.read_bytes()))
            self.assertEqual(read_bands(packed), read_bands(grid))

    def test_fplo_full_path_and_final_point(self):
        c = Fplo2Igor(FPLO/'out-1', FPLO/'+band_kp', points=FPLO/'+points',
                      path_band=FPLO/'+band', path_out=FPLO/'out', check_path_energies=True)
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)/'whole.BND'
            report = c.writefile(out)
            self.assertEqual(list(Path(tmp).glob('*.BND')), [out])
            self.assertEqual(report['path'], ['Gamma','L','Y_1','B_0','T','Gamma','S_1',
                                             'Q_0','F','C_1','T','L','C'])
            self.assertEqual([(p['from_label'],p['to_label']) for p in report['added_connections']],
                             [('Y_1','B_0'),('S_1','Q_0'),('T','L')])
            self.assertEqual(report['mesh'], [12, 12, 12])
            values, assigned, lines = legacy_load(out)
            self.assertTrue(assigned.all())
            np.testing.assert_allclose(values, c.ordered_energies, atol=1e-9, rtol=0)
            self.assertTrue(lines[26].endswith('/0'))
            self.assertTrue(lines[-2].endswith('/1727'))
            self.assertFalse(any(not line for line in lines))
            # Reproduce the old bug by changing ONLY marker numbers.
            for i in range(26, len(lines), 2):
                prefix, marker = lines[i].split('/')
                lines[i] = prefix+'/'+str(int(marker)+1)
            out.write_text('\n'.join(lines)+'\n')
            _, assigned, _ = legacy_load(out)
            self.assertTrue(assigned[:-1].all())
            self.assertFalse(assigned[-1])

    def test_vasp_final_step_units_and_skewed_cell(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            c = Vasp2Igor(xml_fixture(folder))
            report = c.writefile(folder/'v.BND')
            values, assigned, lines = legacy_load(folder/'v.BND')
            self.assertTrue(assigned.all())
            np.testing.assert_allclose(values[:, 0], [.5, 1.5, 2.5, 1.5], atol=1e-10)
            np.testing.assert_allclose(list(map(float, lines[3].split()[:3])), [.5,.25,0])
            np.testing.assert_allclose(list(map(float, lines[4].split()[:3])), [0,0,.25])
            self.assertEqual(report['path'], ['G','X','A','L'])
            self.assertEqual(len(report['added_connections']), 1)

    def test_vasp_inversion_and_magnetic_rejection(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            c = Vasp2Igor(xml_fixture(folder, reduced=True))
            self.assertTrue(c.metadata['inversion_expanded'])
            np.testing.assert_allclose(c.ordered_energies[:, 0], [1,2,3,2])
            with self.assertRaisesRegex(ValueError, 'single-channel'):
                Vasp2Igor(xml_fixture(folder, magnetic=True))
            xml = xml_fixture(folder)
            xml.write_text(xml.read_text().replace('<i name="ISPIN">1</i>', '<i name="ISPIN">2</i>'))
            with self.assertRaisesRegex(ValueError, 'ISPIN=2'):
                Vasp2Igor(xml)
            xml = xml_fixture(folder, reduced=True)
            xml.write_text(xml.read_text().replace('<i name="LSORBIT">F</i>', '<i name="LSORBIT">T</i>'))
            with self.assertRaisesRegex(ValueError, 'required points'):
                Vasp2Igor(xml)
        with self.assertRaisesRegex(ValueError, 'inconsistent energies'):
            ordered_mesh([[.25,0,0],[.75,0,0]], [[1],[2]], [4,1,1], True)

    def test_reject_bad_grids(self):
        for points, energies in [([[0,0,0],[.5,.5,0]], [[0],[0]]),
                                 ([[0,0,0],[1,0,0]], [[0],[0]]),
                                 ([[.25,0,0],[.75,0,0]], [[0],[0]]),
                                 ([[0,0,0]], [[float('nan')]])]:
            with self.assertRaises(ValueError):
                mesh_order(points, energies, np.eye(3))
        with self.assertRaises(ValueError):
            ordered_mesh([[0,0,0]], [[0]], [100,1,1])

    def test_fplo_single_channel_and_absolute_reference(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            grid = folder/'band'
            grid.write_text('# 3 2 1 0 2 2 1 2\n# 0 0 0\n0 1 2\n0 3 4\n')
            with self.assertRaisesRegex(ValueError, 'single-channel'):
                read_bands(grid)
            grid.write_text('# 3 2 1 0 2 1 1 2\n# 0 0 0\n0 3 4\n')
            self.assertEqual(read_bands(grid)[1], [[3,4]])
            (folder/'KPOINTS').write_text('path\n10\nLine-mode\nReciprocal\n0 0 0 G\n0 0 .5 A\n')
            c = Fplo2Igor(FPLO/'out-1', grid, path=folder/'KPOINTS',
                          energy_reference='absolute')
            c.writefile(folder/'one.BND')
            values, assigned, _ = legacy_load(folder/'one.BND')
            self.assertTrue(assigned.all())
            np.testing.assert_allclose(values, [[1,2]], atol=1e-10)

    def test_path_geometry_does_not_replace_grid_energies(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            grid, path, labels = folder/'grid', folder/'path', folder/'labels'
            grid.write_text('# 7 -3 1 0 2 1 121 122\n# 0 0 0\n0 3 4\n')
            path.write_text('# 7 -9 2 0 1 1 1 1\n# 0 0 0\n0 99\n# .5 0 0\n.5 98\n')
            labels.write_text("# 2\n# 'G'\n0 -10\n0 10\n# 'X'\n.5 -10\n.5 10\n")
            c = Fplo2Igor(FPLO/'out-1', grid, points=labels, path_band=path)
            np.testing.assert_allclose(c.bandstransform()*13.6057, [[3,4]])
            with self.assertRaisesRegex(ValueError, 'Fermi energies differ'):
                Fplo2Igor(FPLO/'out-1', grid, points=labels, path_band=path, check_path_energies=True)
            path.write_text(path.read_text().replace('-9 2', '-9 3'))
            with self.assertRaisesRegex(ValueError, 'counts disagree'):
                Fplo2Igor(FPLO/'out-1', grid, points=labels, path_band=path)

    def test_bad_lattice_and_source_overwrite(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            xml = xml_fixture(folder)
            c = Vasp2Igor(xml)
            with self.assertRaisesRegex(ValueError, 'overwrite'):
                c.writefile(xml)
            c.reciprocal[0, 0] = 0
            with self.assertRaisesRegex(ValueError, 'matrices'):
                c.writefile(folder/'bad.BND')
            other = folder/'out'
            other.write_text((FPLO/'out').read_text().replace('5.369900000000000', '5.469900000000000'))
            with self.assertRaisesRegex(ValueError, 'different lattices'):
                Fplo2Igor(FPLO/'out-1', FPLO/'+band_kp', points=FPLO/'+points',
                          path_band=FPLO/'+band', path_out=other)

    def test_cli_both_formats_and_readable_failures(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            xml = xml_fixture(folder)
            commands = [
                ['vasp',str(xml),str(folder/'v.BND')],
                ['fplo','--out',str(FPLO/'out-1'),'--band',str(FPLO/'+band_kp'),
                 '--points',str(FPLO/'+points'),'--path-band',str(FPLO/'+band'),
                 '--output',str(folder/'f.BND')]]
            for args in commands:
                run = subprocess.run([sys.executable,str(ROOT/'main.py'),*args],
                                     cwd=tmp, capture_output=True, text=True)
                self.assertEqual(run.returncode, 0, run.stderr)
                self.assertIn('Wrote',run.stdout)
            for args in commands:
                rejected = subprocess.run([sys.executable,str(ROOT/'main.py'),*args,'--spin','1'],
                                          capture_output=True,text=True)
                self.assertEqual(rejected.returncode,2)
                self.assertIn('unrecognized arguments: --spin 1',rejected.stderr)
            for source in ('fplo', 'vasp'):
                help_run = subprocess.run([sys.executable,str(ROOT/'main.py'),source,'--help'],
                                          capture_output=True,text=True)
                self.assertNotIn('--spin', help_run.stdout)
            xml = xml_fixture(folder, magnetic=True)
            bad = subprocess.run([sys.executable,str(ROOT/'main.py'),'vasp',str(xml),
                                  str(folder/'bad.BND')],capture_output=True,text=True)
            self.assertEqual(bad.returncode,2)
            self.assertIn('single-channel', bad.stderr)
            self.assertNotIn('Traceback',bad.stderr)


if __name__ == '__main__':
    unittest.main()
