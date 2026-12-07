# band2igor

Convert VASP or FPLO eigenvalues on a regular k-point mesh into a Yaresko `.BND` file for Igor Pro. Each run writes one BND containing every exported band and a JSON report with the mesh, band count and plotting path. Use single-channel calculations.

## Run the standalone converters

In GitHub Actions, select **Build converters → Run workflow**. When your platform’s job succeeds, download its artifact and unzip it. Both converters include Python and their dependencies.

| Computer | Artifact |
| --- | --- |
| Windows, Intel or AMD 64-bit | `band2igor-windows-x64` |
| Mac, Apple silicon | `band2igor-macos-arm64` |
| Mac, Intel | `band2igor-macos-x64` |
| Linux, Intel or AMD 64-bit (`x86_64`) | `band2igor-linux-x64` |
| Linux, 64-bit ARM (`aarch64`) | `band2igor-linux-arm64` |

The Linux builds use Ubuntu 22.04. On macOS and Linux, the unzipped artifact contains a `.tar.gz` archive. Extract it to preserve executable permissions. For example, on an Apple silicon Mac, run `tar -xzf band2igor-macos-arm64.tar.gz` in the folder containing the archive.

### Convert a calculation

Copy the appropriate launcher into the folder containing your input files. On Windows, double-click `vasp2igor.exe` or `fplo2igor.exe`. On macOS or Linux, open a terminal in that folder and run `./vasp2igor` or `./fplo2igor`.

| Converter | Files to place beside it | Output |
| --- | --- | --- |
| `vasp2igor` | `vasprun.xml` (or `vasprun.xml.gz`) and a labelled reciprocal line-mode `KPOINTS.path` (or `KPOINTS`) | `vasp.BND` and `vasp.BND.json` |
| `fplo2igor` | Grid log `out`, full-grid `+band_kp` (or `+band_kp.gz`), and either the native path pair `+points` and `+band` or a labelled `KPOINTS.path` | `fplo.BND` and `fplo.BND.json` |

The output files are written in the same folder. Running the converter again replaces them. To try the supplied data, copy the VASP executable into `examples/vasp/TiS2` or the FPLO executable into `examples/fplo/Co3In2S2`.

For custom filenames, pass arguments directly to the launcher. For example, in a macOS or Linux terminal:

```sh
./vasp2igor vasprun.xml.gz TiS2.BND --path KPOINTS.path
./fplo2igor --out out --band "+band_kp.gz" --points "+points" --path-band "+band" --output Co3In2S2.BND
```

In Windows PowerShell:

```powershell
.\vasp2igor.exe vasprun.xml.gz TiS2.BND --path KPOINTS.path
.\fplo2igor.exe --out out --band "+band_kp.gz" --points "+points" --path-band "+band" --output Co3In2S2.BND
```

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

**Convert.** Keep the mesh run’s `vasprun.xml` with eigenvalues and Fermi energy. Separately, write a line-mode `KPOINTS.path` with labelled endpoint pairs in the same reciprocal basis. The TiS_2 example contains 16 bands on a 30 x 30 x 15 mesh.

```sh
d=examples/vasp/TiS2
python main.py vasp "$d/vasprun.xml.gz" results/TiS2.BND --path "$d/KPOINTS.path"
```

## FPLO

**Prepare the calculation.** Converge the self-consistent calculation in FPLO. Using that potential, enable the band-structure calculation in `fedit`. Supply an explicit `=.kp` list covering every fractional mesh point `(i/Nx, j/Ny, k/Nz)`, starting at zero and excluding the repeated boundary at one. Write these as FPLO Cartesian coordinates in units of 2pi/a. Set the export window to cover the desired bands, run FPLO and keep `+band_kp` and the lattice log (`out`). [Example point list](examples/fplo/Co3In2S2/=.kp)

In a separate run directory, generate the labelled symmetry path for the same cell using FPLO’s BANDPLOT menu. Keep `+points` (labels and distances) and `+band` (path coordinates), or supply a labelled reciprocal `KPOINTS.path` with `--path`. All converted energies come from `+band_kp`. The bundled `out` files contain the required lattice section. [FPLO BANDPLOT guide](https://www.fplo.de/wp-content/uploads/2018/01/getting_started.pdf)

**Convert both examples.** Co_3Sn_2S_2 contains bands 108–133 on a 36^3 mesh. Co_3Sn_2S_2 contains bands 112–136 on a 48^3 mesh.

```sh
for material in Co3In2S2 Co3Sn2S2; do
  d="examples/fplo/$material"
  python main.py fplo --out "$d/out" --band "$d/+band_kp.gz" \
    --points "$d/+points" --path-band "$d/+band" --output "results/$material.BND"
done
```

For your own data, substitute the input paths. The commands also accept plain `vasprun.xml` and `+band_kp`. FPLO defaults to energies in eV relative to the Fermi level. Use `--energy-reference absolute` for absolute eigenvalues in eV.

<!-- ## View the bands -->
<!---->
<!-- Open the BND in Igor Pro with `LoadBNDFile`, then use `MakeSpagetti` to plot it. Igor joins successive vertices across native path breaks. The JSON report lists those extra segments. -->
<!---->
<!-- To compare directly calculated FPLO path bands with interpolation from the mesh, run the two Python plotters. Each writes a PNG. -->
<!---->
<!-- ```sh -->
<!-- python -m pip install -r requirements-plot.txt -->
<!-- d=examples/fplo/Co3In2S2 -->
<!-- python plot_fplo.py "$d/+band" --bands 108 133 --output results/path.png -->
<!-- python plot_fplo_mesh.py "$d/+band_kp.gz" --out "$d/out" --output results/mesh.png -->
<!-- ``` -->

<!-- Run the regression tests with `python -m unittest -v`. -->


## A note on a potential bug in the Igor Pro macro

The `LoadBNDFile` function, which parses lines in Yaresko’s BND files, contains a potential bug. Line 791 uses the following loop condition.

```
while( PointNumber < N_expected )
```

BND files use one-based indexing, so the macro skips the final point. As a result, the energy value for each band remains zero at that point, which can make the band gap appear to close.
To address this, we change BND files to use 0-based convention.
