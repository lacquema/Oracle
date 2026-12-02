# Oracle

Oracle (Hervé Beust and Antoine Lacquement) fits the orbits of stellar and planetary companions by Markov chain Monte Carlo. It combines relative astrometry from imaging, radial velocities of the star and of the companions, and the epoch astrometry of Gaia DR4, for one or several companions, bound or unbound.

## Install

You need Python 3.11 or later.

```
pip install oracle-orbits
```

The package comes compiled for Linux (x86_64 and arm64) and macOS (Intel and Apple Silicon), so nothing else is needed there. On Windows, install it inside WSL (Linux). On any other platform, pip compiles the code at install, which needs a Fortran compiler (gfortran).

From a clone of this repository, which also needs gfortran, use `pip install -e .` and then `make compile`.

## Use

```
oracle open
```

This opens the pages of Oracle in your browser, with the documentation and the tools to prepare a run, follow it and analyze its results. A run prepared there is started with `oracle run <file>`, stopped with `oracle stop` and continued with `oracle continue`.

## Cite

If you use Oracle in a publication, please cite [Lacquement et al. (2026)](https://arxiv.org/abs/2609.17322).

## License

BSD 3-Clause, see `LICENSE`. The logo, the icons and the scenes of the home page are reserved, see `site/assets/LICENSE-ARTWORK.txt`. The fonts of the site have their own license (SIL Open Font License, in `site/assets/fonts`).
