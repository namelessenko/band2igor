"""Run the bundled TiS2 VASP example from any working directory."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
sys.path.insert(0, str(PROJECT))
from main import main

if __name__ == '__main__':
    (PROJECT/'results').mkdir(exist_ok=True)
    sample = HERE/'TiS2'
    raise SystemExit(main([
        'vasp', str(sample/'vasprun.xml.gz'), str(PROJECT/'results/vasp_TiS2.BND'),
        '--path', str(sample/'KPOINTS.path')]))
