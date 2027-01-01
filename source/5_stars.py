# %% [markdown]
# # 5. The stars in the LVM fibers
#
# The LVM was not designed to observe individual stars, but each fiber covers 35 arcsec, and the bright stars of the field
# dominate the continuum of some of them. For the Milky Way Mapper (MWM) this gives flux-calibrated optical spectra, from
# 3600 to 9800 Å, of the bright stars in the footprint that fall in a fiber. In this notebook we:
#
# 1. find which fibers contain stars, and their Gaia identifiers;
# 2. compare the parameters of the DAP with those of Gaia, and learn when they cannot be used;
# 3. draw the distribution of the parameters of the stars, from the templates of the fit.
#
# **How the DAP describes the stars.** It fits a combination of *resolved stellar population* (RSP) templates. Each one is
# the average spectrum of many similar stars, here observed by DESI, and its physical parameters are a probability
# distribution of $T_{eff}$, log $g$, [Fe/H] and [α/M] ([Sánchez et al. 2025](https://doi.org/10.3847/1538-3881/ad93bb)). It is not a
# pipeline for stellar parameters: **for a single star use the MWM pipelines when they are available.** The method is
# useful when many stars are in the fiber.
#
# **Data:** the frame of the Rosette nebula (exposure 30873, SDSS DR20), analyzed with the DAP 2.1.6 and 342 templates. The field
# contains the young cluster NGC 2244, with several O and B stars, and many stars of the disk in the same line of sight. The file has
# only the extensions used here, to reduce its size. **Here we
# use the complete frame, with one spectrum for each fiber.** The other notebooks use a binned one, but the light of a
# star is in one fiber, and the binning mixes it with that of its neighbors.

# %%
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.table import Table, join

import lvmdap_tut as lt

lt.set_style()
dap_file = lt.get_file('rosette_fibers')
dap = lt.read_dap(dap_file, components=(1,))

# %% [markdown]
# ## 1. The Gaia stars
#
# The extension `GAIA_STARS` has one row for each pair of star and fiber, with the parameters of the Gaia catalog and the
# fraction of the light of the star in the fiber (`light_frac`: 1 if it is the only one). In the main table:
#
# * `gaia_star`: 1 if at least one Gaia star contributes to the fiber;
# * `gaia_star_scat`: 1 if it is brighter than the light scattered by the instrument;
# * `gaia_frac`: predicted flux of the Gaia stars over the fitted continuum. It is ~1 if the stars explain all of it.
#
# With `source_id` you can look for the same stars in the tables of the MWM. **The identifiers are of the release of Gaia
# given in the header (`GAIAREL`)**. For another release, use the match of the Gaia archive.

# %%
with fits.open(dap_file) as hdus:
    print('Gaia release:', hdus[0].header.get('GAIAREL'))
    gaia = Table(hdus['GAIA_STARS'].data)
gaia['id'] = np.char.strip(np.asarray(gaia['id']).astype(str))
columns = ['id', 'Teff', 'e_Teff', 'Log_g', 'e_Log_g', 'Fe', 'e_Fe', 'sys_vel_st', 'med_flux_st', 'gaia_frac', 'HVCOR']
stars = join(gaia[gaia['light_frac'] > 0.9], dap[columns], keys='id')
stars.sort('phot_g_mean_mag')
print(f'{len(stars)} fibers dominated by one star')
stars['id', 'source_id', 'phot_g_mean_mag', 'teff_gspphot', 'Teff', 'logg_gspphot', 'Log_g'][:8].pprint(max_width=-1)

# %% [markdown]
# The map shows the stellar continuum, with the positions of the Gaia stars of the table. The grey circles are fibers with
# a negative continuum, because of the subtraction of the sky.

# %%
center = (dap['ra'].mean(), dap['dec'].mean())          # degrees
fig, ax = plt.subplots(figsize=(10, 8.5))
lt.field_map(ax, dap, lt.values(dap, 'med_flux_st'), r'log continuum [$10^{-16}$ erg/s/cm$^2$/$\AA$]', log=True, center=center)
x = (np.asarray(stars['ra']) - center[0]) * np.cos(np.radians(center[1])) * 60
y = (np.asarray(stars['dec']) - center[1]) * 60
ax.scatter(x, y, s=150, facecolor='none', edgecolor=lt.GREEN, lw=2.5)
plt.show()

# %% [markdown]
# ## 2. Comparison with Gaia
#
# We compare the temperature, gravity and velocity with those of Gaia (GSP-Phot, from the low-resolution spectra, and the
# radial velocity spectrometer). The velocities of the DAP are corrected with `HVCOR`. We use only the stars with G<13: the
# spectra of the faint ones are contaminated by the emission of the nebula and by the sky.
#
# A single median difference would hide the result, because the hot and the cold stars have opposite errors. Then, we
# separate the stars by their temperature in Gaia.

# %%
bright = stars[stars['phot_g_mean_mag'] < 13]
gaia_teff = lt.values(bright, 'teff_gspphot')
classes = {'cool, <5500 K': (0, 5500, lt.CORAL), 'F and G, 5500-8000 K': (5500, 8000, lt.GREEN), 'A and late B, 8000-12000 K': (8000, 12000, lt.GOLD),
           'OB, >12000 K': (12000, 1e6, lt.BLUE)}


def scatter(difference):
    """Return the robust standard deviation, from the median absolute deviation."""
    return 1.48 * np.median(np.abs(difference - np.median(difference)))


def compare(ax, gaia_name, values, label, limits, error=None):
    """Compare one parameter of the DAP with that of Gaia, with one color for each class of stars."""
    reference = lt.values(bright, gaia_name)
    print(f'{label}, DAP - Gaia')
    for name, (low, high, color) in classes.items():
        use = (gaia_teff >= low) & (gaia_teff < high) & np.isfinite(reference) & np.isfinite(values)
        ax.errorbar(reference[use], values[use], yerr=None if error is None else error[use], fmt='none', ecolor='0.75', zorder=1)
        ax.scatter(reference[use], values[use], color=color, s=110, edgecolor='white', label=name, zorder=2)
        difference = (values - reference)[use]
        if len(difference) > 2:
            print(f'   {name:28s} {len(difference):3d} stars, median {np.median(difference):9.2f}, scatter {scatter(difference):8.2f}')
    ax.plot(limits, limits, color='0.3', ls='--')
    ax.set(xlim=limits, ylim=limits, xlabel=f'{label}, Gaia', ylabel=f'{label}, DAP')


fig, axes = plt.subplots(1, 3, figsize=(24, 8.5))
compare(axes[0], 'teff_gspphot', lt.values(bright, 'Teff'), r'$T_{eff}$ (K)', (3500, 45000), lt.values(bright, 'e_Teff'))
compare(axes[1], 'logg_gspphot', lt.values(bright, 'Log_g'), r'log $g$', (1, 7.5), lt.values(bright, 'e_Log_g'))
compare(axes[2], 'radial_velocity', lt.values(bright, 'sys_vel_st') + lt.values(bright, 'HVCOR'), 'Velocity (km/s)', (-120, 180))
axes[0].set(xscale='log', yscale='log')
for axis in (axes[0].xaxis, axes[0].yaxis):
    axis.set_major_locator(plt.FixedLocator([5000, 10000, 20000, 40000]))
    axis.set_major_formatter('{x:.0f}')
    axis.set_minor_formatter('')
handles, labels = axes[0].get_legend_handles_labels()
fig.legend(handles, labels, loc='outside upper center', ncol=4)
plt.show()

# %% [markdown]
# **The result depends on the type of the star:**
#
# * **F and G stars:** the temperature agrees, with a median difference of 70 K and a scatter of ~550 K. This is the region
#   where the library has most of its stars.
# * **Cool stars, most of them giants:** the DAP gives ~1500 K more, and a log $g$ 1.7 larger. The fit prefers warmer
#   templates of dwarf stars.
# * **OB stars:** the DAP gives ~9000 K less. There are no templates like these stars in the library, and the fit uses the
#   hottest ones that it has. **Never use the DAP temperatures of the OB stars.**
# * **Velocities:** the scatter is ~8 km/s for the cool stars and ~19 km/s for the F and G stars, with a shift of about
#   −10 km/s. For the OB stars, with few and broad lines, the scatter is ~60 km/s and they cannot be used.
#
# The error bars are much smaller than these differences. They only include the noise of the spectrum, and not the limits of the
# library.

# %% [markdown]
# ## 3. From the coefficients to the distribution of the parameters
#
# The extension `COEFFS` has the weight $w_i$ of each template in each spectrum ($\sum w_i=1$). As each template has a
# distribution $P_i$ of its parameters, that of the spectrum is
#
# $$P(x,y) = \sum_i w_i\,P_i(x,y).$$
#
# It is **weighted by the light at 5500 Å**, not by the number of stars. We compare the brightest star of the
# field, an O or early B star, and the brightest star of type F or G, with the sum of all the stars with G<13. The grey background is
# the region covered by the library: the fit cannot find stars outside of it.

# %%
with fits.open(dap_file) as hdus:
    table = Table(hdus['COEFFS'].data)
with fits.open(lt.get_file('templates')) as hdus:
    header, pdf = hdus['PDF_TEFF_LOGG'].header, np.asarray(hdus['PDF_TEFF_LOGG'].data, float)
table.sort(['id_fib', 'rsp'])
templates = len(pdf)
weights = np.asarray(table['COEFF'], float).reshape(-1, templates)
weights_id = np.char.strip(np.asarray(table['id'][::templates]).astype(str)).tolist()
log_teff = header['CRVAL1'] + header['CDELT1'] * np.arange(pdf.shape[2])
log_g = header['CRVAL2'] + header['CDELT2'] * np.arange(pdf.shape[1])
print(f'{len(weights)} spectra with coefficients, {templates} templates')


def level(density, fraction):
    """Return the density whose contour contains a fraction of the probability."""
    ordered = np.sort(density.ravel())[::-1]
    return ordered[np.searchsorted(np.cumsum(ordered), fraction * ordered.sum())]


def smooth(image, width=2):
    """Smooth an image with a Gaussian of the given width, in bins."""
    kernel = np.exp(-0.5 * (np.arange(-4 * width, 4 * width + 1) / width) ** 2)
    for axis in (0, 1):
        image = np.apply_along_axis(np.convolve, axis, image, kernel / kernel.sum(), mode='same')
    return image


hot = bright[gaia_teff > 20000][0]                                  # the table is ordered by magnitude
cold = bright[(gaia_teff > 5500) & (gaia_teff < 6500)][0]
rows = [weights_id.index(name) for name in bright['id']]
light = np.clip(np.asarray(bright['med_flux_st'], float), 0, None)
mixture = (weights[rows] * light[:, None]).sum(axis=0) / light.sum()

fig, ax = plt.subplots(figsize=(11, 8))
extent = (log_teff[0], log_teff[-1], log_g[0], log_g[-1])
library = pdf.sum(axis=0)
ax.imshow(np.sqrt(library / library.max()), extent=extent, origin='lower', aspect='auto', cmap='Greys', vmax=2)
for weight, color, label in ((mixture, lt.GOLD, f'{len(bright)} stars with G<13'), (weights[weights_id.index(cold['id'])], lt.CORAL, f"F or G star, G={cold['phot_g_mean_mag']:.1f}"),
                             (weights[weights_id.index(hot['id'])], lt.BLUE, f"O or B star, G={hot['phot_g_mean_mag']:.1f}")):
    density = smooth(np.tensordot(weight, pdf, axes=1))
    ax.contour(log_teff, log_g, density, sorted({level(density, 0.9), level(density, 0.5)}), colors=[color], linewidths=2.5)
    ax.plot([], [], color=color, lw=4, label=label)
for star, color in ((cold, lt.CORAL), (hot, lt.BLUE)):
    if np.isfinite(star['teff_gspphot']):
        ax.scatter(np.log10(star['teff_gspphot']), star['logg_gspphot'], marker='*', s=600, color=color, edgecolor='0.2', zorder=5)
ax.set(xlim=(4.7, 3.5), ylim=(8.5, 0), xlabel=r'log $T_{eff}$ (K)', ylabel=r'log $g$')
ax.legend(loc='upper left')
plt.show()

# %% [markdown]
# The contours contain 50% and 90% of the probability, and the star symbols are the values of Gaia. For the star of type F or G,
# the value of Gaia is inside of the contours. **For the O or B star it is far from the region covered by the library.** The fit
# describes its blue spectrum with stars of 6000-9000 K and some white dwarfs (log $g$ > 6), which are among the hottest templates
# of the library. This is why the DAP gives a low temperature and a very high gravity for the OB stars.
#
# ## Before you use these numbers
#
# 1. **S/N.** Use the bright fibers. In the faint ones, the parameters are interpolated from their neighbors.
# 2. **The errors are lower limits.** They only include the noise.
# 3. **Hot stars.** The library is based on DESI, and it has very few massive young stars. Use a specific catalog of OB stars.
# 4. **Velocities.** Only for bright stars of type F or later, and with a systematic error of ~10 km/s.
#
# **Exercises**
#
# 1. Select your favorite stars of the MWM. Are they in this field? Match by `source_id`, or by position.
# 2. Repeat the comparison with the stars with 13<G<15. For which type of stars is the DAP still useful?
# 3. Repeat Section 3 with `PDF_TEFF_MET`, to study the metallicity.
