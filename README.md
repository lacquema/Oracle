# Oracle

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24968056.svg)](https://doi.org/10.5281/zenodo.24968056)

Oracle (Hervé Beust and Antoine Lacquement) fits the orbits of stellar and planetary companions by Markov chain Monte Carlo. It combines relative astrometry from imaging, radial velocities of the star and of the companions, and the epoch astrometry of Gaia DR4, for one or several companions, bound or unbound.

The [website](https://lacquema.github.io/Oracle/) prepares, follows and analyzes fits in the browser. Only running one needs an installation. The [documentation](https://lacquema.github.io/Oracle/docs/index.html) has everything else. What follows is for those who stay in the terminal.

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

A word between `< >` stands for what you give: `<file.toml>` a parameter file, written by Prepare or by hand, and `<run>` the folder that `oracle run` makes for the fit, next to the parameter file. `oracle --help` lists the commands, and [Commands](https://lacquema.github.io/Oracle/docs/index.html#commands) describes them all.

The files are described in the documentation, in [Parameter file](https://lacquema.github.io/Oracle/docs/preparing.html#parameters), [Data files](https://lacquema.github.io/Oracle/docs/preparing.html#data) and [Output files](https://lacquema.github.io/Oracle/docs/results.html#outputs). Eight finished runs to start from are in [examples](https://github.com/lacquema/Oracle/tree/main/examples), and open from the [documentation](https://lacquema.github.io/Oracle/docs/examples.html) in Prepare or Analyze.

## Cite

If you use Oracle in a publication, please cite [Lacquement et al. 2026, A&A 714, A247](https://doi.org/10.1051/0004-6361/202662146). The code itself has a DOI on Zenodo, [10.5281/zenodo.24968056](https://doi.org/10.5281/zenodo.24968056), for all its versions, and Zenodo gives each version its own.

## License

BSD 3-Clause, see `LICENSE`. The logo, the icons and the scenes of the home page are reserved, see `site/assets/LICENSE-ARTWORK.txt`. The fonts of the site have their own license (SIL Open Font License, in `site/assets/fonts`).
