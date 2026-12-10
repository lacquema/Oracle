# Oracle

*Orbital Reconstruction and Analysis for CompLex Exosystems*

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24968056.svg)](https://doi.org/10.5281/zenodo.24968056)

By Hervé Beust and Antoine Lacquement.

Oracle fits the orbits of stellar and planetary companions with a Markov chain Monte Carlo sampler. It combines relative astrometry from imaging and interferometry, radial velocities of the central star and of the companions, and Gaia DR4 epoch astrometry, for one or several companions in hierarchical systems. Orbits are computed in universal variables, so bound and unbound trajectories are fitted on the same footing. A Levenberg-Marquardt fit gives the starting point, then parallel chains sample the orbital elements, the individual masses and the parallax, with priors on the masses, the distance and the flux of the companions. The core is written in Fortran with OpenMP and driven by a Python command line. A browser interface, running locally, prepares the fits, follows the runs and analyzes the results.

The interface is also on the [website](https://lacquema.github.io/Oracle/), and only running a fit needs an installation. The [documentation](https://lacquema.github.io/Oracle/docs/index.html) has everything else. What follows is for those who stay in the terminal.

## Install

With Python 3.11 or later and [pipx](https://pipx.pypa.io):

```
pipx install oracle-orbits
```

Other ways, what to do when it does not work, and how to change the code are in [Installation](https://lacquema.github.io/Oracle/docs/index.html#install).

## Use in a terminal

```
oracle open                  # open the site in the browser, with your runs
oracle run <file.toml>       # start a fit from a parameter file
oracle stop <run>            # save its state and stop it
oracle continue <run>        # continue it
oracle update                # install the last version
```

`<file.toml>` is a parameter file, written by Prepare or by hand, and `<run>` the folder of a run, in that of its system. `oracle stop` and `oracle continue` also take the parameter file of the run. The [names](https://lacquema.github.io/Oracle/docs/index.html#names) are those of the documentation. `oracle --help` lists the commands, and [Commands](https://lacquema.github.io/Oracle/docs/index.html#commands) describes them all.

The files are described in the documentation, in [Parameter file](https://lacquema.github.io/Oracle/docs/preparing.html#parameters), [Data files](https://lacquema.github.io/Oracle/docs/preparing.html#data) and [Output files](https://lacquema.github.io/Oracle/docs/results.html#outputs). Eight finished runs to start from are in [examples](https://github.com/lacquema/Oracle/tree/main/examples), and open from the [documentation](https://lacquema.github.io/Oracle/docs/examples.html) in Prepare or Analyze.

Problems and questions are welcome in the [issues](https://github.com/lacquema/Oracle/issues).

## Cite

If you use Oracle in a publication, please cite [Lacquement et al. 2026, A&A 714, A247](https://doi.org/10.1051/0004-6361/202662146). The code itself has a DOI on Zenodo, [10.5281/zenodo.24968056](https://doi.org/10.5281/zenodo.24968056), for all its versions, and Zenodo gives each version its own.

## License

BSD 3-Clause, see `LICENSE`. The logo, the icons and the scenes of the home page are reserved, see `site/assets/LICENSE-ARTWORK.txt`. The fonts of the site have their own license (SIL Open Font License, in `site/assets/fonts`).
