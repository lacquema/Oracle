# Oracle examples

Eight systems, each with its input data (`data/`) and a finished run (`fit/`, with its parameter file, the measurements it used, and its results).

| Folder | Data | Content |
|---|---|---|
| `one-companion` | Simulated | Imaging only, a planet of 10 Mjup |
| `two-companions` | Simulated | Imaging, radial velocities, and Gaia, a brown dwarf and a planet |
| `flyby` | Simulated | Imaging and relative radial velocities, a red dwarf passing by on an unbound orbit |
| `binary-star` | Simulated | Imaging and Gaia, a tight binary of two M dwarfs seen almost face-on |
| `pz-tel` | Published | Imaging only, PZ Tel B, a brown dwarf on a nearly radial path, bound or not |
| `gg-tau` | Published | Imaging and interferometry, GG Tau A, a hierarchical triple of young stars, the fit of Lacquement et al. 2026 |
| `gaia-4` | Gaia DR4 pre-release | Gaia-4, a giant planet around a low-mass star |
| `gaia-bh3` | Gaia DR4 pre-release | Gaia BH3, a black hole of about 33 solar masses |

## See them in the browser

1. Download the code (**Code**, then **Download ZIP**, on [GitHub](https://github.com/lacquema/Oracle)) and keep the folder `examples` somewhere in your home folder.
2. Install Oracle (https://lacquema.github.io/Oracle/docs/index.html#install), then run `oracle open`.
3. On **Follow**, add this folder. The eight runs appear, and each opens in **Analyze** or **Prepare**.

Without installing anything, the [documentation](https://lacquema.github.io/Oracle/docs/examples.html) opens each example in Prepare, filled with its data, or its results in Analyze.

## Run one yourself

Open a run in **Prepare** from **Follow**, then **Run**. Or, in a terminal, in the folder of the system, with the parameter file of its run:

    oracle run fit/parameters.toml

The new run goes into a new folder, `fit_2`, next to `fit`, which it never overwrites.

To try the Gaia window of Prepare, drop the file `gaia_dr4_epoch_astrometry_….csv.gz` of a Gaia system in the Data box.

The Gaia measurements come from the pre-release of Gaia DR4 (ESA/Gaia/DPAC). The positions of PZ Tel B are those of Beust et al. 2016, A&A 587, A89, table 2, which gathers Mugrauer et al. 2012, Biller et al. 2010 and 2013, Ginski et al. 2014 and their own NACO images, and one position of 2022 from Franson and Bowler 2023, AJ, doi:10.3847/1538-3881/acca18. The positions of GG Tau A are those of Lacquement et al. 2026, A&A 714, A247, with Ab1 to Ab2 from Duchêne et al. 2024, and Aa to Ab from Toci et al. 2024, brought to Ab1, with one new SPHERE epoch.
