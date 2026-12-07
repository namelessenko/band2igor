"""Launch the converter for files beside the packaged executable."""
from pathlib import Path
import sys

from main import main


def required(folder, *names):
    for name in names:
        path = folder / name
        if path.is_file():
            return str(path)
    raise FileNotFoundError(f"Expected {' or '.join(names)} in {folder}")


def folder_args(source, folder):
    output = str(folder / f"{source}.BND")
    if source == "vasp":
        xml = required(folder, "vasprun.xml", "vasprun.xml.gz")
        path = required(folder, "KPOINTS.path", "KPOINTS")
        return [xml, output, "--path", path]

    log = required(folder, "out")
    band = required(folder, "+band_kp", "+band_kp.gz")
    args = ["--out", log, "--band", band, "--output", output]
    if (folder / "+points").is_file() and (folder / "+band").is_file():
        return args + ["--points", str(folder / "+points"), "--path-band", str(folder / "+band")]
    if (folder / "KPOINTS.path").is_file():
        return args + ["--path", str(folder / "KPOINTS.path")]
    raise FileNotFoundError(f"Expected both +points and +band, or KPOINTS.path, in {folder}")


def launch(source):
    if sys.argv[1:]:
        return main([source, *sys.argv[1:]])
    folder = Path(sys.executable if getattr(sys, "frozen", False) else sys.argv[0]).resolve().parent
    try:
        return main([source, *folder_args(source, folder)])
    except OSError as error:
        print(error, file=sys.stderr)
        return 2
    finally:
        if sys.stdin is not None and sys.stdin.isatty():
            print("Press Enter to close.", end="", flush=True)
            sys.stdin.readline()
