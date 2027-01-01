# %% [markdown]
# # 4. A galaxy with two exposures: M33
#
# The LVM maps the nearby galaxies with several pointings. In this notebook we join two exposures of M33 (~840 kpc, where
# one aperture of 7 fibers covers ~400 pc), and we:
#
# 1. draw maps of a mosaic;
# 2. compare the quality of the exposures;
# 3. see its rotation;
# 4. separate the ionization by young stars from the others;
# 5. estimate the gradient of the oxygen abundance.
#
# **The Milky Way in front of the galaxy.** Between us and M33 there is ionized gas and stars of the Milky Way. In the survey, for
# the galaxies of the Local Volume, the DAP makes two passes: it measures the emission of the Milky Way in the spectra
# outside the galaxy, subtracts it (and the known foreground stars), and fits the galaxy again. **M33 fills these two
# fields, and there are no spectra outside it.** For this reason we made only one fit, centered in the velocity of
# M33. Its gas is at about -180 km/s, and that of the Milky Way close to 0 km/s, and the LVM resolution (~75 km/s in Hα)
# separates them. In this table **`C01` is the galaxy**. The foreground stars are not subtracted.
#
# **Data:** exposures 5511 and 5512 of the [SDSS DR20](https://www.sdss.org/dr20/) (DRP 1.2.0), analyzed with the DAP 2.1.6.

# %%
import matplotlib.pyplot as plt
import numpy as np
from astropy.table import vstack

import lvmdap_tut as lt

lt.set_style()
M33 = (23.4621, 30.6599)                             # center, degrees

# %% [markdown]
# ## 1. Join the exposures
#
# We keep only the columns that we need, and we put one table after the other. The identifier `id` is
# `EXPOSURE.NUMBER`. It is unique, and `exposure` tells the origin of each row. Each exposure has its own `HVCOR`.

# %%
LINES = ('Hbeta_4861.36', '[OIII]_5006.84', 'Halpha_6562.85', '[NII]_6583.45', '[SII]_6716.44', '[SII]_6730.82')
columns = ['id', 'ra', 'dec', 'exposure', 'HVCOR', 'med_flux_st']
columns += [f'{q}_{line}_best_C01' for line in LINES for q in ('flux', 'e_flux', 'vel', 'e_vel', 'EW')]
tables = [lt.read_dap(lt.get_file(name), components=(1,))[columns] for name in ('m33_south', 'm33_north')]
m33 = vstack(tables, metadata_conflicts='silent')
for table in tables:
    print(f"exposure {table['exposure'][0]}: {len(table)} apertures, HVCOR {table['HVCOR'][0]:.1f} km/s")

halpha = lt.values(m33, 'flux_Halpha_6562.85_best_C01')
error = lt.values(m33, 'e_flux_Halpha_6562.85_best_C01')
fig, axes = plt.subplots(1, 2, figsize=(19, 10))
lt.field_map(axes[0], m33, np.where(halpha > 3 * error, halpha, np.nan), r'log F(H$\alpha$) [$10^{-16}$ erg/s/cm$^2$/aperture]', log=True, center=M33)
lt.rgb_map(axes[1], m33, '[SII]_6716.44', 'Halpha_6562.85', '[OIII]_5006.84', center=M33)
plt.show()

# %% [markdown]
# ## 2. Are the two exposures equally good?
#
# **Always check it before you join data.** The intrinsic ratio Hα/Hβ is ~2.86, and the dust can only increase it
# ([Osterbrock & Ferland 2006](https://ui.adsabs.harvard.edu/abs/2006agna.book.....O)). A value clearly below it is not physical.

# %%
south = np.asarray(m33['exposure']).astype(int) == 5511
balmer = lt.line_ratio(m33, 'Halpha_6562.85', 'Hbeta_4861.36', minimum=5)
continuum = lt.values(m33, 'med_flux_st')
fig, axes = plt.subplots(1, 2, figsize=(19, 6.5))
for rows, color, label in ((south, lt.CORAL, 'south, 5511'), (~south, lt.BLUE, 'north, 5512')):
    axes[0].hist(np.log10(continuum[rows & (continuum > 0)]), bins=np.linspace(2, 4, 41), color=color, alpha=0.6, label=label)
    axes[1].hist(balmer[rows], bins=np.linspace(0, 8, 41), color=color, alpha=0.6)
    print(f'{label}: median continuum {np.nanmedian(continuum[rows]):.0f}, median Ha/Hb {np.nanmedian(balmer[rows]):.2f}')
axes[1].axvline(2.86, color='0.3', ls='--')
axes[0].set(xlabel=r'log continuum [$10^{-16}$ erg/s/cm$^2$/$\AA$]', ylabel='Number of apertures')
axes[1].set(xlabel=r'H$\alpha$ / H$\beta$')
axes[0].legend()
plt.show()

# %% [markdown]
# **The south exposure has a problem.** Its continuum is ~4 times that of the north, and most of its Hα/Hβ ratios are below
# the theoretical limit. The excess of continuum is already in the frame of the DRP: it is not the light of M33. The model of the stars
# has then a wrong absorption in Hβ, and the flux of this weak line is too high. The equivalent widths are too low.
#
# What can we use? Close to the border of the two fields, the fluxes of Hα, [N II] and [S II] agree within ~20%, and the
# velocities within a few km/s. Then we use both exposures for the maps and the rotation, and **only the north one for
# everything that needs Hβ or the equivalent width.**

# %% [markdown]
# ## 3. Rotation
#
# The systemic velocity of M33 is approximately -180 km/s. The gas of the Milky Way is close to 0 km/s. If in some
# apertures it is brighter than that of M33, they appear with velocities close to zero, and not to those of their neighbors.

# %%
good = halpha > 10 * error
velocity = np.where(good, lt.values(m33, 'vel_Halpha_6562.85_best_C01') + m33['HVCOR'], np.nan)
fig, axes = plt.subplots(1, 2, figsize=(19, 10))
lt.field_map(axes[0], m33, velocity, 'Heliocentric velocity (km/s)', cmap=lt.DIV, vmin=-280, vmax=-80, center=M33)
axes[1].hist(velocity[good], bins=np.arange(-400, 101, 10), color=lt.BLUE, alpha=0.8)
axes[1].axvline(0, color='0.3', ls='--')
axes[1].set(xlabel='Heliocentric velocity (km/s)', ylabel='Number of apertures')
plt.show()
print(f'{good.sum()} apertures with S/N>10, {np.sum(velocity[good] > -50)} of them with v > -50 km/s')

# %% [markdown]
# ## 4. What ionizes the gas?
#
# The first panel is the diagram of [Baldwin et al. (1981)](https://ui.adsabs.harvard.edu/abs/1981PASP...93....5B), with the
# curve of [Kewley et al. (2001)](https://ui.adsabs.harvard.edu/abs/2001ApJ...556..121K). The color is the equivalent width
# of Hα. In the DAP **the emission has a negative equivalent width**, so we change its sign. The regions ionized by
# young stars have high values (>6 Å, [Sánchez 2020](https://doi.org/10.1146/annurev-astro-012120-013326)). The second panel
# shows that [S II]/Hα is higher where the gas is diffuse. The diagram has only the north exposure.

# %%
n2 = np.log10(lt.line_ratio(m33, '[NII]_6583.45', 'Halpha_6562.85'))
o3 = np.where(south, np.nan, np.log10(lt.line_ratio(m33, '[OIII]_5006.84', 'Hbeta_4861.36')))
s2 = np.log10(lt.line_ratio(m33, ['[SII]_6716.44', '[SII]_6730.82'], 'Halpha_6562.85'))
ew = -lt.values(m33, 'EW_Halpha_6562.85_best_C01')

fig, axes = plt.subplots(1, 2, figsize=(19, 7.5))
points = axes[0].scatter(n2, o3, c=np.log10(np.where(ew > 0, ew, np.nan)), s=60, cmap=lt.SEQ, vmin=0.5, vmax=2.5)
x = np.linspace(-1.8, 0.3, 100)
axes[0].plot(x, 0.61 / (x - 0.47) + 1.19, color='0.3', ls='--')
axes[0].set(xlabel=r'log [N II]/H$\alpha$', ylabel=r'log [O III]/H$\beta$', xlim=(-1.8, 0.5), ylim=(-1.5, 1.2))
fig.colorbar(points, ax=axes[0], label=r'log |EW(H$\alpha$)| ($\AA$)')
axes[1].scatter(np.log10(np.where(halpha > 0, halpha, np.nan)), s2, s=50, color=lt.BLUE, alpha=0.6)
axes[1].set(xlabel=r'log F(H$\alpha$) [$10^{-16}$ erg/s/cm$^2$/aperture]', ylabel=r'log [S II]/H$\alpha$')
plt.show()

# %% [markdown]
# ## 5. The oxygen abundance
#
# We select the apertures of the north exposure ionized by young stars, and we use the calibrator O3N2 of
# [Marino et al. (2013)](https://ui.adsabs.harvard.edu/abs/2013A%26A...559A.114M): 12+log(O/H) = 8.533 - 0.214 O3N2, with
# O3N2 = log([O III]/Hβ) - log([N II]/Hα). It is valid for -1.1 < O3N2 < 1.7, and its scatter is 0.18 dex. The distance to
# the center is corrected for the inclination of the disk (54°, with a position angle of 23°).
#
# The method was calibrated with complete H II regions. Here one aperture can have a part of a region, or several of them with
# diffuse gas, and this also changes O3N2. The gradient is only an example.

# %%
def disk_radius(table, center, angle=23.0, inclination=54.0, distance=840.0):
    """Return the distance to the center in the plane of the disk, in kpc (angles in degrees, distance in kpc)."""
    x, y = lt.offsets(table, center)
    angle = np.radians(angle)
    major = x * np.sin(angle) + y * np.cos(angle)
    minor = (x * np.cos(angle) - y * np.sin(angle)) / np.cos(np.radians(inclination))
    return np.hypot(major, minor) / 60 * np.pi / 180 * distance


o3n2 = o3 - n2
young = (ew > 6) & (o3 < 0.61 / (n2 - 0.47) + 1.19) & (n2 < 0.3) & (o3n2 > -1.1) & (o3n2 < 1.7)
abundance = np.where(young, 8.533 - 0.214 * o3n2, np.nan)
radius = disk_radius(m33, M33)
slope, zero = np.polyfit(radius[young], abundance[young], 1)

fig, axes = plt.subplots(1, 2, figsize=(19, 8.5), width_ratios=(1, 1.2))
lt.field_map(axes[0], m33, abundance, '12 + log(O/H)', center=M33)
axes[1].scatter(radius, abundance, s=50, color=lt.BLUE, alpha=0.6)
r = np.array([0, np.nanmax(radius[young])])
axes[1].plot(r, zero + slope * r, color=lt.CORAL, lw=3, label=f'{slope:.3f} dex/kpc')
axes[1].set(xlabel='Radius in the disk (kpc)', ylabel='12 + log(O/H)')
axes[1].legend()
plt.show()
print(f'{young.sum()} apertures, gradient {slope:.3f} dex/kpc, value at the center {zero:.2f}')

# %% [markdown]
# **Exercises**
#
# 1. Where does the rotation change fastest? Compare the velocity along the major axis (position angle of 23°) with that along the minor axis.
# 2. Repeat the gradient with only the brightest apertures in Hα. Does it change?
# 3. Find NGC 604, the giant H II region in the north-east (RA 23.638, Dec +30.784). Is it in the field?
