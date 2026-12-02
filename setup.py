"""Installation with pip: `pip install .` (or `pip install git+<url of the repository>`) compiles the Fortran (gfortran and make needed) and puts the four programs
in the package (oracle/bin), so that `oracle run` works from any folder, without the clone.

The compilation runs in a temporary copy of code/mcmc and of the Makefile, so the clone is left as it is.
With `pip install -e .` nothing is compiled: `oracle run` then takes code/bin of the clone (`make compile`).
"""
import os
import shutil
import subprocess
import tempfile

from setuptools import Distribution, setup
from setuptools.command.build_py import build_py

try:
    from setuptools.command.bdist_wheel import bdist_wheel
except ImportError:                                  # setuptools < 70
    from wheel.bdist_wheel import bdist_wheel

PROGRAMS = ["astrom_mcmco", "astrom_mcmco_par", "astrom_univ_mcmco", "astrom_univ_mcmco_par"]


class build_with_fortran(build_py):
    def run(self):
        super().run()
        if self.editable_mode:
            return
        here = os.path.dirname(os.path.abspath(__file__))
        site = os.path.join(here, "site")
        if os.path.isdir(site):                      # the pages of the site, served by oracle serve
            shutil.copytree(site, os.path.join(self.build_lib, "oracle", "site"), dirs_exist_ok=True,
                            ignore=shutil.ignore_patterns("charte", "zz_*", ".*", "README.md"))
        for tool in ("gfortran", "make"):
            if not shutil.which(tool):
                raise SystemExit(f"oracle: {tool} is needed to compile the Fortran. Install gfortran and make, on macOS with "
                                 "`brew install gcc`, on Debian or Ubuntu with `sudo apt install gfortran make`.")
        out = os.path.join(self.build_lib, "oracle", "bin")
        os.makedirs(out, exist_ok=True)
        with tempfile.TemporaryDirectory() as tmp:
            shutil.copy(os.path.join(here, "Makefile"), tmp)
            shutil.copytree(os.path.join(here, "code", "mcmc"), os.path.join(tmp, "code", "mcmc"),
                            ignore=shutil.ignore_patterns("*.o", "*.mod"))
            for d in ("lib", "bin"):
                os.makedirs(os.path.join(tmp, "code", d))
            print("oracle: compiling the Fortran (about a minute)")
            done = subprocess.run(["make", "compile"], cwd=tmp, capture_output=True, text=True)
            if done.returncode:
                raise SystemExit("oracle: the Fortran did not compile.\n" + done.stdout[-3000:] + done.stderr[-3000:])
            for p in PROGRAMS:
                shutil.copy2(os.path.join(tmp, "code", "bin", p), out)
        # the version, read by oracle run for status.json: the commit of the sources if known, -modified if the
        # Fortran or the Python were changed since
        try:
            git = lambda *a: subprocess.run(["git", "-C", here, *a], capture_output=True, text=True).stdout.strip()
            commit = git("rev-parse", "--short", "HEAD")
            if commit and git("status", "--porcelain", "--", "code", "oracle"):
                commit += "-modified"
        except OSError:
            commit = ""
        with open(os.path.join(out, "BUILD"), "w") as f:
            f.write(commit or "unknown")


class BinaryDistribution(Distribution):
    """The package holds compiled programs: a wheel for each platform, with everything at its root (platlib), so that
    delocate (macOS) and auditwheel (Linux) can bundle the gfortran libraries next to them."""
    def has_ext_modules(self):
        return True


class platform_wheel(bdist_wheel):
    def get_tag(self):
        return ("py3", "none", super().get_tag()[2])   # no Python code compiled: any Python 3


setup(distclass=BinaryDistribution, cmdclass={"build_py": build_with_fortran, "bdist_wheel": platform_wheel})
