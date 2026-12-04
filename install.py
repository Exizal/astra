"""Build a private environment, reusing matching installed Windows wheels offline."""
import importlib.metadata as metadata
from pathlib import Path
import shutil
import subprocess
import sys
import venv
ROOT=Path(__file__).resolve().parent


def main():
    if sys.version_info[:2]!=(3,13):
        raise SystemExit("ASTRA setup requires 64-bit Python 3.13. Install it from python.org and rerun setup.bat.")
    target=ROOT/".venv"
    venv.EnvBuilder(with_pip=True,system_site_packages=False).create(target)
    exe=target/"Scripts"/"python.exe"
    deps=[line.split("==") for line in (ROOT/"requirements-lock.txt").read_text().splitlines() if line]
    def matches():
        for name,version in deps:
            try:
                if metadata.version(name)!=version: return False
            except metadata.PackageNotFoundError: return False
        return True
    if matches():
        print("Installing matching local packages into the isolated environment.",flush=True)
        dest=target/"Lib"/"site-packages"
        for name,_ in deps:
            dist=metadata.distribution(name)
            for item in dist.files or []:
                if ".." in item.parts or item.is_absolute() or "__pycache__" in item.parts: continue
                src=Path(dist.locate_file(item))
                if not src.is_file(): continue
                path=dest/item
                path.parent.mkdir(parents=True,exist_ok=True)
                shutil.copy2(src,path)
    else:
        subprocess.run([str(exe),"-m","pip","install","--only-binary=:all:","-r",str(ROOT/"requirements-lock.txt")],check=True)
    subprocess.run([str(exe),"-c","import sqlite3,numpy,matplotlib; from astra.archive import training; training(); print('ASTRA ready. Open launch.bat.')"],cwd=ROOT,check=True)


if __name__=="__main__": main()
