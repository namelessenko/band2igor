# band2igor

Convert VASP or FPLO eigenvalues on a regular k-point mesh into a Yaresko `.BND` file for Igor Pro. Each run writes one BND containing every exported band and a JSON report with the mesh, band count and plotting path. Use single-channel calculations.

## Install

Run these commands from the repository root with Python 3.9 or newer.

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
mkdir -p results
```

## VASP

**Prepare the calculation.** For a scalar, nonmagnetic calculation, use your structure (`POSCAR`), matching `POTCAR` and converged electronic settings. Run a static self-consistent calculation with `NSW=0`, `ISPIN=1` and `ISYM=-1`. Use an automatic Gamma-centred `KPOINTS` mesh with zero shift. Choose `NBANDS` to cover the energies of interest and converge the mesh density. For a fixed-density LDA/GGA run using a converged `CHGCAR`, see the [input templates](templates/vasp/). [VASP mesh settings](https://vasp.at/wiki/KPOINTS) · [Symmetry](https://vasp.at/wiki/ISYM) · [Charge density](https://vasp.at/wiki/ICHARG)

**Convert.** Keep the mesh run’s `vasprun.xml` with eigenvalues and Fermi energy. Separately, write a line-mode `KPOINTS.path` with labelled endpoint pairs in the same reciprocal basis. The TiS₂ example contains 16 bands on a 30 × 30 × 15 mesh.

```sh
d=examples/vasp/TiS2
python main.py vasp "$d/vasprun.xml.gz" results/TiS2.BND --path "$d/KPOINTS.path"
```

## FPLO

**Prepare the calculation.** Converge the self-consistent calculation in FPLO. Using that potential, enable the band-structure calculation in `fedit`. Supply an explicit `=.kp` list covering every fractional mesh point `(i/Nx, j/Ny, k/Nz)`, starting at zero and excluding the repeated boundary at one. Write these as FPLO Cartesian coordinates in units of 2π/a. Set the export window to cover the desired bands, run FPLO and keep `+band_kp` and the lattice log (`out`). [Example point list](examples/fplo/Co3In2S2/=.kp)

In a separate run directory, generate the labelled symmetry path for the same cell using FPLO’s BANDPLOT menu. Keep `+points` (labels and distances) and `+band` (path coordinates), or supply a labelled reciprocal `KPOINTS.path` with `--path`. All converted energies come from `+band_kp`. The bundled `out` files contain the required lattice section. [FPLO BANDPLOT guide](https://www.fplo.de/wp-content/uploads/2018/01/getting_started.pdf)

**Convert both examples.** Co₃In₂S₂ contains bands 108–133 on a 36³ mesh. Co₃Sn₂S₂ contains bands 112–136 on a 48³ mesh.

```sh
for material in Co3In2S2 Co3Sn2S2; do
  d="examples/fplo/$material"
  python main.py fplo --out "$d/out" --band "$d/+band_kp.gz" \
    --points "$d/+points" --path-band "$d/+band" --output "results/$material.BND"
done
```

For your own data, substitute the input paths. The commands also accept plain `vasprun.xml` and `+band_kp`. FPLO defaults to energies in eV relative to the Fermi level. Use `--energy-reference absolute` for absolute eigenvalues in eV.

## View the bands

Open the BND in Igor Pro with `LoadBNDFile`, then use `MakeSpagetti` to plot it. Igor joins successive vertices across native path breaks. The JSON report lists those extra segments.

To compare directly calculated FPLO path bands with interpolation from the mesh, run the two Python plotters. Each writes a PNG.

```sh
python -m pip install -r requirements-plot.txt
d=examples/fplo/Co3In2S2
python plot_fplo.py "$d/+band" --bands 108 133 --output results/path.png
python plot_fplo_mesh.py "$d/+band_kp.gz" --out "$d/out" --output results/mesh.png
```

Run the regression tests with `python -m unittest -v`.
