"""Run the bundled magnetic FPLO example from any working directory."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
sys.path.insert(0, str(PROJECT))
from main import main

if __name__ == '__main__':
    (PROJECT/'results').mkdir(exist_ok=True)
    sample = HERE/'Co3Sn2S2'
    raise SystemExit(main([
        'fplo', '--out', str(sample/'out'), '--band', str(sample/'+band_kp.gz'),
        '--points', str(sample/'+points'), '--path-band', str(sample/'+band'),
        '--output', str(PROJECT/'results/fplo_magnetic_hires.BND')]))
