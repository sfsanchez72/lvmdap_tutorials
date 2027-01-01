# LVM-DAP tutorials, MWM-LVM Joint Workshop (January 2027)

Tutorials to use the products of the LVM Data Analysis Pipeline, **version 2.1.6**. They are for people who have never used LVM data.
They adapt the DR20 tutorials of the SDSS meeting in Leuven (July 2026, DAP 1.2.0): shorter, with the functions in one file, and with the names of the columns of 2.1.6.

## Start

```sh
git clone https://github.com/sfsanchez72/lvmdap_tutorials.git
cd lvmdap_tutorials
pip install -r requirements.txt
jupyter lab
```

Open `1_quick_start.ipynb`. The notebooks have the results, so they can also be read on GitHub.

| Notebook | Content | Adapted from (DR20) |
|---|---|---|
| `1_quick_start.ipynb` | **live demonstration**: maps, velocities, line ratios, one spectrum | Helix DAP tutorial |
| `2_helix_nebula.ipynb` | integrated fluxes, estimators, dust, radial profiles | Helix DAP tutorial |
| `3_spectra_and_models.ipynb` | MODEL file: spectra, residuals, spectrum of the gas | read model tutorial |
| `4_m33_mosaic.ipynb` | mosaic of two exposures of a galaxy: rotation, ionization, abundances | Mosaic DAP tutorial |
| `5_stars.ipynb` | the stars in the fibers, Gaia, distribution of the stellar parameters | Helix DAP tutorial (last part) |
| `6_install_and_run.ipynb` | install and run the DAP, Python and Rust, and compare the results | new |

`COLUMN_NAMES.md`: equivalence between the names of DR20 and those of 2.1.6. `lvmdap_tut.py`: the functions. Only `numpy`, `astropy` and `matplotlib` are needed. The LVM-DAP does not have to be installed for the notebooks 1-5.

`fill_gaia_tables.py`: adds the Gaia tables to a finished DAP file, when the archive did not answer during the run.

`install_python.sh` and `install_rust.sh`: installation of both versions in a new directory (~1 and ~2 minutes in a server with a fast connection, ~1.7 GB in total). Tested from zero on 2026-12-31 (Linux x86-64, Python 3.12, Rust 1.100).

## Plan for one hour

| Minutes | |
|---|---|
| 0-5 | What the DAP does, and the rule of the names of the columns (Sections 1 and 2 of the notebook 1) |
| 5-25 | Notebook 1, running it with the audience |
| 25-55 | In groups: nebulae (2, 3), galaxies (4), stars and MWM (5), or the exercises of the notebook 1 |
| 55-60 | Questions, documentation and contact |

The installation (6) is not for the live part. Those interested install it before the session, or start the example in a terminal and continue with other notebook: 15 minutes with Python, 2.5 with Rust.

## Data

The frames are **binned** in apertures of 7 fibers (`lvm-dap-bin-frame FRAME.fits DIRECTORY --hex-radius 1`): more S/N, smaller files and faster analysis. The notebook of the stars uses single fibers, because the binning mixes the light of a star with that of its neighbors.

| File | Content |
|---|---|
| `dap-rsp342-sn5-bin-00004297.dap.fits.gz`, `...model.fits.gz` | Helix nebula, 259 apertures of 7 fibers: measurements, and spectra with their models |
| `dap-rsp342-sn5-bin-00005511.dap.fits.gz`, `...5512...` | M33, two exposures, 259 apertures each |
| `rosette_fibers.dap.fits.gz` | Rosette nebula, all the fibers (for the stars). Only the extensions `PT`, `RSP`, `COEFFS`, `BEST_ELINES_*`, `GAIA_*` and `INFO` |
| `rosette_python_seed1.dap.fits.gz`, `rosette_rust_seed1...`, `rosette_rust_seed2...` | example of the notebook 6, analyzed with both versions and two random seeds |
| `desi-d48ts-obs-cl-342_pdf.fits.gz` | distribution of the parameters of the 342 stellar templates |

The input frames are public (SDSS DR20, DRP 1.2.0). Those of the Helix and M33 are in the tile 11111, and that of the Rosette in the tile 1041904. The repository of the DAP has a binned version of the last one. They were analyzed with the tag `2.1.6.261231` of the DAP. M33 fills the two fields, and the emission of the Milky Way cannot be measured outside the galaxy. Then it was analyzed with one fit centered in its velocity, without the subtraction of the Milky Way. The public frame 5511 has an excess of continuum (~4 times that of 5512), and Hα/Hβ is not physical (1.5): notebook 4 shows it, and uses only 5512 for Hβ, the equivalent widths and the abundances. The Gaia archive was not available during the analysis of the Rosette (all the fibers) and of the frame 5512: their Gaia tables were added after the fit, with the same function of the DAP. **These DAP files are not part of DR20.** They are examples for the tutorials.

**The notebooks download the files that they need the first time** (~150 MB in total, 56 MB the largest), from the [release `data-2.1.6`](https://github.com/sfsanchez72/lvmdap_tutorials/releases/tag/data-2.1.6). They are saved in `data/`, or in `~/home/lvm_tutorial_data` in the SDSS BinderHub. To use other directory, define the variable `LVM_TUTORIAL_DATA`.

## For the authors

The notebooks are written from `source/*.py`: `python build.py --execute`. `prepare_data.py` writes the file of the templates without their spectra.

**Not adapted.** `lvm_dr20_SFrame_view` only uses the frames of the DRP, so it does not depend on the version of the DAP. `lvm_dr20_generate_model`: use the notebook `lvm-dap-gen-out-mod` of the [repository](https://github.com/sdss/lvmdap). `lvm_dr20_drpall_dapall_qa_bitmask`: there are no summary and quality files of the version 2.1.6 yet.

## Authors and license

Sebastián F. Sánchez and the SDSS-V LVM team. MIT License. Questions and problems: open an issue in this repository.

## References

[Drory et al. 2024](https://arxiv.org/abs/2405.01637) (LVM), [Sánchez et al. 2025](https://doi.org/10.3847/1538-3881/ad93bb) (LVM-DAP), [code and documentation](https://github.com/sdss/lvmdap).
