# Oracle

[Website](https://lacquema.github.io/Oracle/) · [Documentation](https://lacquema.github.io/Oracle/docs/index.html)

Oracle (Hervé Beust and Antoine Lacquement) fits the orbits of stellar and planetary companions by Markov chain Monte Carlo. It combines relative astrometry from imaging, radial velocities of the star and of the companions, and the epoch astrometry of Gaia DR4, for one or several companions, bound or unbound.

## Install

With Python 3.11 or later and [pipx](https://pipx.pypa.io):

```
pipx install oracle-orbits
```

To get pipx, `brew install pipx` on macOS or `sudo apt install pipx` on Debian and Ubuntu, then `pipx ensurepath` and a new terminal. On Windows, do it in WSL. Without pipx, use a Python environment:

```
python3 -m venv ~/oracle-env
source ~/oracle-env/bin/activate
pip install oracle-orbits
```

It comes compiled for macOS 15 or later and for Linux (glibc 2.28 or later). Elsewhere, pip compiles it, which needs gfortran and make. The [documentation](https://lacquema.github.io/Oracle/docs/index.html#install) has the details and what to do when it does not work. `oracle update` installs a newer version.

To change Oracle, clone this repository and, in a Python environment, use `pip install -e .` (a link to the clone, not a copy) and then `make compile`, which needs gfortran and make.

## Examples

Five systems with their data and a finished run, simulated or from the Gaia DR4 pre-release, are in [examples](examples).

## Use

```
oracle open
```

This opens the pages of Oracle in your browser, with the documentation and the tools to prepare a run, follow it and analyze its results. A run prepared there is started with `oracle run <file>`, stopped with `oracle stop` and continued with `oracle continue`.

## Cite

If you use Oracle in a publication, please cite [Lacquement et al. (2026)](https://arxiv.org/abs/2609.17322).

## License

BSD 3-Clause, see `LICENSE`. The logo, the icons and the scenes of the home page are reserved, see `site/assets/LICENSE-ARTWORK.txt`. The fonts of the site have their own license (SIL Open Font License, in `site/assets/fonts`).
