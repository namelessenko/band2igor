"""Convert VASP or FPLO full-grid eigenvalues to one Yaresko BND file."""
import argparse
from pathlib import Path
import xml.etree.ElementTree as ET

if __package__:
    from .vasp2igor import Vasp2Igor
    from .fplo2igor import Fplo2Igor
else:
    from vasp2igor import Vasp2Igor
    from fplo2igor import Fplo2Igor


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='source', required=True)
    vasp = commands.add_parser('vasp', help='Read a regular-mesh vasprun.xml')
    vasp.add_argument('xml')
    vasp.add_argument('output')
    vasp.add_argument('--path', help='Labelled reciprocal line-mode KPOINTS; default: beside XML')
    fplo = commands.add_parser('fplo', help='Read FPLO out and full-grid +band_kp')
    fplo.add_argument('--out', required=True, help='FPLO log or its lattice section')
    fplo.add_argument('--band', required=True, help='Full-grid +band_kp')
    fplo.add_argument('--kp', help='Optional matching =.kp for coordinate precision')
    group = fplo.add_mutually_exclusive_group(required=True)
    group.add_argument('--points', help='Native +points labels; requires --path-band')
    group.add_argument('--path', help='Alternative labelled reciprocal line-mode KPOINTS')
    fplo.add_argument('--path-band', help='Complete native path +band (geometry)')
    fplo.add_argument('--path-out', help='Path calculation log to check the lattice')
    fplo.add_argument('--check-path-energies', action='store_true',
                      help='Also require matching EF and shared energies (same calculation only)')
    fplo.add_argument('--output', required=True)
    fplo.add_argument('--energy-reference', choices=('relative', 'absolute'), default='relative',
                      help='Whether input energies are E-EF or absolute eV (default: relative)')
    args = parser.parse_args(argv)
    print(f'Program: {Path(__file__).resolve()}')
    try:
        if args.source == 'vasp':
            converter = Vasp2Igor(args.xml, args.path)
        else:
            converter = Fplo2Igor(args.out, args.band, kp=args.kp, points=args.points,
                                 path_band=args.path_band, path_out=args.path_out, path=args.path,
                                 energy_reference=args.energy_reference,
                                 check_path_energies=args.check_path_energies)
        report = converter.writefile(args.output)
    except (ValueError, OSError, EOFError, ET.ParseError) as error:
        parser.exit(2, f'{args.source.upper()} conversion failed: {error}\n')
    print(f"Wrote {report['output']}")
    print(f"Grid: {report['mesh']}; bands: {report['bands']}")
    print('Path: '+' -> '.join(report['path']))
    if report['added_connections']:
        print('Igor connects these originally separate path components: '+', '.join(
            f"{c['from_label']} -> {c['to_label']}" for c in report['added_connections']))
    print('Details: '+report['output']+'.json')
    if min(report['mesh']) < 10:
        print('Coarse mesh: check interpolation convergence before interpreting curves.')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
