"""Build ASTRA-Windows.zip: program, frozen experiment, tests, docs and the latest report. No personal data or caches."""
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
INCLUDE = ["app.py", "install.py", "run_experiment.py", "launch.bat", "setup.bat",
           "stop.bat", "requirements.txt", "requirements-lock.txt", "README.md", "LICENSE", "CONTRIBUTING.md", ".gitignore"]
FOLDERS = ["astra", "web", "tests", "tools", "docs", "samples", "experiments", "reports"]
# The Pi Mensae sector-1 FITS is the reference-planet control used by the report and tests.
EXTRA = ["research/cache/tess2018206045859-s0001-0000000261136679-0120-s_lc.fits"]


def build(out=ROOT / "ASTRA-Windows.zip"):
    files = [ROOT / f for f in INCLUDE + EXTRA if (ROOT / f).is_file()]
    for folder in FOLDERS:
        files += [p for p in (ROOT / folder).rglob("*") if p.is_file() and "__pycache__" not in p.parts]
    assert (ROOT / "experiments" / "ASD-1.json").is_file(), "frozen experiment missing"
    with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as z:
        for p in sorted(files):
            z.write(p, Path("ASTRA") / p.relative_to(ROOT))
    return out, len(files)


if __name__ == "__main__":
    print(build())
