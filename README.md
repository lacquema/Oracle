# Oracle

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
oracle run fit.toml        # start a fit
oracle stop <run>          # save its state and stop it
oracle continue <run>      # continue it
oracle update              # install the last version
```

The files are described in the documentation, in [Parameter file](https://lacquema.github.io/Oracle/docs/index.html#parameters), [Data files](https://lacquema.github.io/Oracle/docs/index.html#data) and [Output files](https://lacquema.github.io/Oracle/docs/index.html#outputs). Seven finished runs to start from are in [examples](https://github.com/lacquema/Oracle/tree/main/examples).

## Cite

If you use Oracle in a publication, please cite [Lacquement et al. (2026)](https://arxiv.org/abs/2609.17322).

## License

BSD 3-Clause, see `LICENSE`. The logo, the icons and the scenes of the home page are reserved, see `site/assets/LICENSE-ARTWORK.txt`. The fonts of the site have their own license (SIL Open Font License, in `site/assets/fonts`).
