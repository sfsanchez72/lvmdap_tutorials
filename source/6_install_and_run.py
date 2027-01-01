# %% [markdown]
# # 6. Install and run the LVM-DAP
#
# The other notebooks only read the products of the DAP, and they do not need it. This one is for people who want to
# **analyze their own data**: an LVM frame, the same frame in larger apertures, or other spectra.
#
# There are two versions, with the same commands, the same configuration files and the same format of the products:
#
# | | Python 2.1.6 | Rust 3.2.4 |
# |---|---|---|
# | Repository | [sdss/lvmdap](https://github.com/sdss/lvmdap) | [sfsanchez72/lvmdap_rust](https://github.com/sfsanchez72/lvmdap_rust) |
# | Role | reference version | faster version of the same algorithms |
# | Installation | `pip`, a few minutes | has to be compiled, a few minutes |
# | Systems | Python 3.11 or 3.12 | Linux x86-64 only |
# | Use it for | first tests, notebooks, changes in the code | many frames |
#
# **Which one?** Start with Python. Use Rust when the time of the analysis is a problem. It has been compared with Python
# mainly with **binned** frames. For complete frames (~1800 fibers) the comparison is not finished.
#
# The commands of this notebook are for a **terminal**, not for a cell. The last section compares the results of both.

# %% [markdown]
# ## 1. Install the Python version
#
# Use always a new environment. Never install it in the `base` environment of conda.
#
# ```sh
# mkdir -p ~/lvmdap_tutorial && cd ~/lvmdap_tutorial
# git clone --depth 1 https://github.com/sdss/lvmdap.git
# python3.12 -m venv dapenv
# source dapenv/bin/activate
# export PYTHONNOUSERSITE=1              # ignore the packages of ~/.local
# python -m pip install ./lvmdap
# lvm-dap-conf --version                 # lvm-dap 2.1.6
# ```
#
# With conda, replace the third and fourth lines by `conda create -n lvmdap -c conda-forge python=3.12` and
# `conda activate lvmdap`. It needs ~1 GB of disk. The script `install_python.sh` makes all the steps:
# `bash install_python.sh`.

# %% [markdown]
# ## 2. Run the example
#
# The repository includes a small example: the Rosette nebula (exposure 30873, SDSS DR20) binned in 49 apertures, two small
# libraries of stellar templates, and the Gaia stars of the field. `lvm-dap-run` is the simplest command. It makes the same
# steps as the survey: it selects the configuration for the type of target (Milky Way, Magellanic Clouds or nearby
# galaxy), estimates the velocity, and fits the spectra.
#
# ```sh
# cd ~/lvmdap_tutorial
# export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1          # one thread for each worker
# EX=lvmdap/_examples/rosette
#
# lvm-dap-run $EX/lvmSFrame-bin-00030873.fits.gz rosette \
#     --rsp-file lvmdap/_rsp/rsp-36.fits --rsp-nl-file lvmdap/_rsp/rsp-4.fits \
#     --gaia-cache-dir $EX/gaia_cache \
#     --output-path results_python --output-profile compact --fiber-workers 4
# ```
#
# | Argument | Content |
# |---|---|
# | first | the frame (`lvmSFrame-*.fits`) |
# | second | a label. It is the name of the output files |
# | `--rsp-file`, `--rsp-nl-file` | templates for the final fit, and for the kinematics and the dust |
# | `--fiber-workers` | spectra analyzed at the same time. Not more than the number of cores |
#
# In a shared computer this example took 15 minutes with Python, and 2.5 with Rust.
#
# **A test with only four apertures** (~5 minutes: the integrated spectrum is always analyzed first). Copy the configuration of the survey, add one line, and use it with `--yaml`
# (Python version only):
#
# ```sh
# cp lvmdap/_legacy/lvm-dap_SN5_general_2.1.6.yaml quick.yaml
# printf '\nny_range: [0, 4]\n' >> quick.yaml
# lvm-dap-run $EX/lvmSFrame-bin-00030873.fits.gz quick --yaml quick.yaml \
#     --rsp-file lvmdap/_rsp/rsp-36.fits --rsp-nl-file lvmdap/_rsp/rsp-4.fits \
#     --gaia-cache-dir $EX/gaia_cache --output-path results_quick --output-profile compact --fiber-workers 2
# ```

# %% [markdown]
# ## 3. Install the Rust version
#
# It has to be compiled. We need Linux x86-64, [Rust](https://rustup.rs), a C compiler, `make`, `pkg-config` and the headers
# of zlib (in Ubuntu: `sudo apt install build-essential pkg-config zlib1g-dev`).
#
# The program uses the same library of linear algebra as Python (OpenBLAS), and for this reason we first need the
# environment of Section 1. **Two libraries are needed, that of NumPy and that of SciPy.**
#
# ```sh
# cd ~/lvmdap_tutorial
# git clone --depth 1 https://github.com/sfsanchez72/lvmdap_rust.git
# SITE=$(dapenv/bin/python -c 'import numpy, pathlib; print(pathlib.Path(numpy.__file__).parents[1])')
# cd lvmdap_rust
# mkdir -p target/blaslink
# ln -s $SITE/numpy.libs/libscipy_openblas64_-*.so target/blaslink/libscipy_openblas64_.so
# ln -s $SITE/scipy.libs/libscipy_openblas-*.so target/blaslink/libscipy_openblas.so
# LIBRARY_PATH=$PWD/target/blaslink cargo build --release --locked \
#     --features "openblas64 qhull tap wcs plots rizzma"
# ```
#
# The script `install_rust.sh` makes these steps, and writes the file `rust_env.sh` with the variables needed to use it.

# %% [markdown]
# ## 4. Run the example with Rust
#
# **Use a new terminal.** The commands have the same names as those of Python, and it is easy to run the wrong one. Check
# it with `lvm-dap-conf --version`: 3.2.4 is Rust and 2.1.6 is Python.
#
# ```sh
# cd ~/lvmdap_tutorial
# source rust_env.sh
# lvm-dap-conf --version                 # lvm-dap 3.2.4
# EX=lvmdap/_examples/rosette
#
# lvm-dap-run $EX/lvmSFrame-bin-00030873.fits.gz rosette \
#     --rsp-file lvmdap/_rsp/rsp-36.fits --rsp-nl-file lvmdap/_rsp/rsp-4.fits \
#     --gaia-cache-dir $EX/gaia_cache \
#     --output-path results_rust --output-profile compact --fiber-workers 4
# ```
#
# The variable `LVMDAP_SOURCE_ROOT`, defined in `rust_env.sh`, is the directory of the Python repository: the lists of
# emission lines, the masks and the configuration are read from it.

# %% [markdown]
# ## 5. Compare the results
#
# Both write the same files. `LABEL.dap.fits.gz` has the measurements and `LABEL.model.fits.gz` the spectra. Those that
# start with `m_` are of the integrated spectrum. We read them with the functions of the other notebooks. Here we use the
# results of the example, included with the tutorials. For yours, change the names of the files.

# %%
import matplotlib.pyplot as plt
import numpy as np

import lvmdap_tut as lt

lt.set_style()
python = lt.read_dap(lt.get_file('rosette_python'))
rust = lt.read_dap(lt.get_file('rosette_rust'))
rust_2 = lt.read_dap(lt.get_file('rosette_rust_2'))
print('Versions:', python.meta['DAP_VER'], 'and', rust.meta['DAP_VER'])
print('Same apertures in the same order:', np.array_equal(python['id'], rust['id']))

# %% [markdown]
# The DAP uses random numbers to estimate the errors and to combine the templates. Two runs with different seeds are not
# identical, even with the same version. We have three runs: Python and Rust with the same seed, and Rust with other seed.
# The seed is defined in the configuration (`random_seed: 1`). Without it, each run uses a different one, and it is written
# in the file `LABEL.yaml` of the results.

# %%
LINES = {r'H$\alpha$': 'Halpha_6562.85', '[N II]': '[NII]_6583.45', '[S II]': '[SII]_6716.44', r'H$\beta$': 'Hbeta_4861.36',
         '[O III]': '[OIII]_5006.84'}
CASES = {'Rust / Python, same seed': (python, rust), 'Rust / Rust, other seed': (rust, rust_2)}
fig, axes = plt.subplots(1, 2, figsize=(18, 6.5), sharey=True)
for ax, (title, (one, two)) in zip(axes, CASES.items()):
    print(title)
    for (label, line), color in zip(LINES.items(), (lt.CORAL, lt.GOLD, lt.PURPLE, lt.BLUE, lt.GREEN)):
        first, second = (lt.values(table, f'flux_{line}_best_C01') for table in (one, two))
        error = lt.values(one, f'e_flux_{line}_best_C01')
        percent = 100 * (second / first - 1)
        ax.scatter(first / error, percent, color=color, s=60, alpha=0.8, label=label)
        print(f'   {line:15s} 90% of the apertures below {np.nanpercentile(abs(percent), 90):.3f}%, maximum {np.nanmax(abs(percent)):.2f}%')
    ax.axhline(0, color='0.3', ls='--')
    ax.set(xscale='log', xlabel='S/N of the flux', title=title)
axes[0].set_ylabel('Difference of flux (%)')
axes[1].legend(ncol=2)
plt.show()

# %% [markdown]
# **With the same seed both versions give the same fluxes.** With other seed, most of the apertures do not change, and a few
# differ by ~1% or more. The Rosette is very bright, with S/N of several hundreds, and these differences can be several
# times the error of the DAP file, which does not include them. For bright lines, add ~1% to the errors.
#
# In rare cases the difference is larger. In a test with other seed, one aperture changed its flux of Hβ by 9%, because the
# second component of the gas (`C02`) had a negative flux. If a value is important, look at both components, and repeat the
# analysis with other seed.

# %% [markdown]
# ## 6. Your own data
#
# 1. **Frame.** Download a `lvmSFrame` from the [archive of DR20](https://dr20.sdss.org/sas/dr20/spectro/lvm/redux/1.2.0/)
#    (~0.5 GB).
# 2. **Templates.** For science use the library with 342 templates, and that with 36 for `--rsp-nl-file` (~255 MB):
#    [Zenodo, version 57](https://doi.org/10.5281/zenodo.25768488). The products of the survey with version 2.1.6 were made
#    with [version 48](https://doi.org/10.5281/zenodo.24582771). **Do not mix the stellar parameters of both.**
# 3. **Bin it first.** A complete frame needs hours with Python, and several GB of memory. With apertures the analysis is
#    much faster, and the S/N is higher:
#
# ```sh
# lvm-dap-bin-frame lvmSFrame-00004297.fits binned --hex-radius 2
# lvm-dap-run binned/lvmSFrame-bin-00004297.fits helix --rsp-file desi-d57ts-obs-cl-342.fits \
#     --rsp-nl-file desi-d57ts-obs-cl-36.fits --gaia-cache-dir gaia_cache --output-path results \
#     --output-profile compact --fiber-workers 8
# ```
#
# 4. **Internet.** For a new field the DAP looks for the stars in the Gaia archive, and for nearby galaxies in SIMBAD. If they
#    do not answer (or if their answer cannot be read: it happens now in Rust with SIMBAD), the analysis continues, but a
#    galaxy that is not in the list of the survey (`_legacy/lvm_LV_galaxies.csv`) can be analyzed as a field of the Milky Way. Look at `GAIASTAT` and
#    `PNTNOTE` in the header of the DAP file.
#
# ## Problems and solutions
#
# | Problem | Solution |
# |---|---|
# | `lvm-dap-run: command not found` | activate the environment: `source dapenv/bin/activate`, or `source rust_env.sh` |
# | the version is not the expected one | both versions are in the same `PATH`. Open a new terminal |
# | errors of NumPy or matplotlib at the start | packages of `~/.local`: `export PYTHONNOUSERSITE=1` |
# | it is slow and uses all the cores | `export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1` |
# | the columns `gaia_*` are −1 and `GAIASTAT` is `failed` | the Gaia archive did not answer (HTTP 503). The fit is still valid. If you need the stars, run it again later: no fit uses this catalog |
# | Rust: `unable to find library -lscipy_openblas` | the second link of Section 3 is missing |
# | Rust: `error while loading shared libraries` | `source rust_env.sh` in this terminal |
# | Rust: `Unsupported: nx_range/ny_range` | this option only works in Python |
#
# **Differences to remember.** In the current files of Python, the line [S III] 9069 is at 9068.60 Å. In the production
# with Rust 3.2.4 it is at 9069.00 Å, and then the name of the column changes. In this tutorial both use the files of Python,
# and the names are the same.
#
# **More information:** [documentation of the DAP](https://github.com/sdss/lvmdap/tree/main/docs/sphinx/source),
# [notebooks with each step of the analysis](https://github.com/sdss/lvmdap/tree/main/notebooks), and the
# [README of the Rust version](https://github.com/sfsanchez72/lvmdap_rust).
