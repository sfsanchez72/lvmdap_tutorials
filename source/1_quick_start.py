# %% [markdown]
# # 1. Quick start with the products of the LVM-DAP
#
# **MWM-LVM Joint Workshop, January 2027. Live demonstration, 20-30 minutes.**
#
# The Local Volume Mapper (LVM) observes the sky with a hexagonal unit of ~1800 fibers, each with a diameter of 35.3
# arcsec, in a field of ~0.5 degrees. The Data Reduction Pipeline (DRP) gives one calibrated spectrum for each fiber
# (3600-9800 Å, R~4000). The **Data Analysis Pipeline (DAP)** separates the light of the stars from that of the ionized
# gas, and measures the properties of both for each spectrum.
#
# In this notebook we open one DAP file and we answer four questions:
#
# 1. Where is the ionized gas?
# 2. How does it move?
# 3. What is its ionization?
# 4. Does the spectrum agree with the table?
#
# **Example.** The Helix nebula (NGC 7293), the nearest bright planetary nebula, at ~200 pc. It is the exposure 4297 of the
# [SDSS Data Release 20](https://www.sdss.org/dr20/). The public frame (DRP 1.2.0) was analyzed with the **version 2.1.6 of
# the DAP**. The DAP files published in DR20 are of version 1.2.0 and have other names of columns (see `COLUMN_NAMES.md`).
#
# **References:** [Drory et al. 2024](https://arxiv.org/abs/2405.01637) (LVM);
# [Sánchez et al. 2025](https://doi.org/10.3847/1538-3881/ad93bb) (LVM-DAP);
# [documentation and code](https://github.com/sdss/lvmdap).

# %% [markdown]
# ## 1. Open the file
#
# `lvmdap_tut.py` is a small file with the functions of these tutorials. It only needs `numpy`, `astropy` and `matplotlib`.
# `read_dap` joins the extensions of the DAP file in one table, with **one row for each spectrum**.
#
# **We use a binned frame.** Before the analysis, the spectra of each fiber and its six neighbors were added, with the command
# `lvm-dap-bin-frame FRAME.fits DIRECTORY --hex-radius 1`. We have 259 apertures and not ~1800 fibers. The S/N is higher, and
# the analysis is much faster, but we lose spatial resolution (~1.6 arcmin and not 35 arcsec). The format of the file is the same.

# %%
import matplotlib.pyplot as plt
import numpy as np

import lvmdap_tut as lt

lt.set_style()
dap = lt.read_dap(lt.get_file('helix'))
print(f"{len(dap)} spectra and {len(dap.colnames)} columns. Version of the DAP: {dap.meta['DAP_VER']}")
dap['id', 'ra', 'dec', 'flux_Halpha_6562.85_best_C01', 'vel_Halpha_6562.85_best_C01'][:4]

# %% [markdown]
# ## 2. The names of the columns
#
# Do not read the list. Learn the rule:
#
# `quantity _ line _ wavelength _ estimator _ component`, e.g., **`flux_Halpha_6562.85_best_C01`**
#
# | Part | Values |
# |---|---|
# | quantity | `flux` ($10^{-16}$ erg/s/cm$^2$ in each aperture), `vel` (km/s), `sigma_kms` (km/s, corrected for the resolution), `EW` (Å). Their errors start with `e_` |
# | estimator | `best`: the recommended one. It is selected for each line and aperture between moments (NP) and Gaussian fits (PM, PEK) |
# | component | `C01`: main component. `C02`: second one along the line of sight, if it is detected |
#
# `find_columns` looks for the columns that contain some texts.

# %%
print(lt.find_columns(dap, 'Halpha', 'best_C01'))
print(lt.find_columns(dap, 'flux_[OIII]', 'best_C01'))

# %% [markdown]
# ## 3. Where is the ionized gas?
#
# Each circle is one aperture. The flux covers a large range, so we draw its logarithm.

# %%
HELIX = (337.4106, -20.8372)                        # center, degrees
halpha = lt.values(dap, 'flux_Halpha_6562.85_best_C01')
error = lt.values(dap, 'e_flux_Halpha_6562.85_best_C01')

fig, ax = plt.subplots(figsize=(10, 8.5))
lt.field_map(ax, dap, halpha, r'log F(H$\alpha$) [$10^{-16}$ erg/s/cm$^2$/aperture]', log=True, center=HELIX)
plt.show()

# %% [markdown]
# ## 4. How does it move?
#
# The velocities are measured in the frame of the observatory. **`HVCOR` has to be added** to obtain the heliocentric one.
# We only use the apertures with S/N > 10. For the velocities we use a color map with two colors, centered in the median.
#
# With respect to the center, the outer gas is approaching in the north-east and receding in the south-west. The nebula also expands at ~20-30 km/s, but
# the near and the far sides are added in each aperture, and the expansion appears as a broader line.
#
# **In the map of the dispersion most of the ring is grey (no value).** The gas is there, but the line is as narrow as the
# instrumental resolution (~30 km/s in Hα), and its real width cannot be measured.

# %%
good = halpha > 10 * error
velocity = np.where(good, lt.values(dap, 'vel_Halpha_6562.85_best_C01') + dap['HVCOR'], np.nan)
sigma = np.where(good, lt.values(dap, 'sigma_kms_Halpha_6562.85_best_C01'), np.nan)
center = np.nanmedian(velocity)

fig, axes = plt.subplots(1, 2, figsize=(18, 7.5))
lt.field_map(axes[0], dap, velocity, 'Heliocentric velocity (km/s)', cmap=lt.DIV, vmin=center - 25, vmax=center + 25, center=HELIX)
lt.field_map(axes[1], dap, sigma, 'Velocity dispersion (km/s)', center=HELIX)
plt.show()
print(f'Median velocity {center:.1f} km/s, median dispersion {np.nanmedian(sigma):.1f} km/s')

# %% [markdown]
# ## 5. What is its ionization?
#
# First, one image with three lines: [N II] in red, Hα in green and [O III] in blue. Each color is normalized by its own
# maximum, so it is only qualitative. Then the ratio [N II]/Hα, calculated only where both lines have S/N > 5.
#
# The central star is very hot. The high-ionization gas is inside and that of low ionization outside.

# %%
fig, axes = plt.subplots(1, 2, figsize=(18, 7.5))
lt.rgb_map(axes[0], dap, '[NII]_6583.45', 'Halpha_6562.85', '[OIII]_5006.84', center=HELIX)
n2 = np.log10(lt.line_ratio(dap, '[NII]_6583.45', 'Halpha_6562.85', minimum=5))
o3 = np.log10(lt.line_ratio(dap, '[OIII]_5006.84', 'Hbeta_4861.36', minimum=5))
lt.field_map(axes[1], dap, n2, r'log [N II]/H$\alpha$', center=HELIX)
plt.show()

# %% [markdown]
# In the diagnostic diagram of [Baldwin, Phillips & Terlevich (1981)](https://ui.adsabs.harvard.edu/abs/1981PASP...93....5B)
# each point is one aperture, and the color is the distance to the center. The curve is the maximum for the ionization by
# young stars ([Kewley et al. 2001](https://ui.adsabs.harvard.edu/abs/2001ApJ...556..121K)). It is only a reference: the
# ionizing source here is a hot white dwarf, and the abundances are those of a planetary nebula.

# %%
radius = np.hypot(*lt.offsets(dap, HELIX))
fig, ax = plt.subplots(figsize=(9.5, 7.5))
points = ax.scatter(n2, o3, c=radius, s=22, cmap=lt.SEQ)
x = np.linspace(-1.6, 0.35, 100)
ax.plot(x, 0.61 / (x - 0.47) + 1.19, color='0.3', ls='--', label='Kewley et al. (2001)')
ax.set(xlabel=r'log [N II]/H$\alpha$', ylabel=r'log [O III]/H$\beta$', xlim=(-1.6, 1.0), ylim=(-1.2, 1.7))
ax.legend(loc='lower left')
fig.colorbar(points, label='Distance to the center (arcmin)')
plt.show()

# %% [markdown]
# ## 6. Does the spectrum agree with the table?
#
# **Always look at some spectra before using the numbers.** The MODEL file contains the observed spectrum (`org_spec`), the
# model of the stars (`model_spec`) and that of the emission lines (`gas_model_best_C01`). The row is the same as in the
# table. We take the brightest spectrum in Hα.

# %%
model_file = lt.get_file('helix_model')
row = np.nanargmax(halpha)
wave, planes = lt.read_model(model_file, [row])
observed, stars, gas = (planes[name][0] for name in ('org_spec', 'model_spec', 'gas_model_best_C01'))

fig, axes = plt.subplots(1, 2, figsize=(18, 6.5))
for ax, limits in zip(axes, ((4830, 5030), (6530, 6750))):
    window = (wave > limits[0]) & (wave < limits[1])
    ax.step(wave[window], observed[window], where='mid', color='0.35', label='observed')
    ax.plot(wave[window], (stars + gas)[window], color=lt.CORAL, label='model')
    ax.set(xlabel=r'Wavelength ($\AA$)', xlim=limits)
axes[0].set_ylabel(r'Flux ($10^{-16}$ erg/s/cm$^2$/$\AA$)')
axes[0].legend()
plt.show()
print(f"Aperture {dap['id'][row]}: F(Ha) = {halpha[row]:.0f} +- {error[row]:.0f}, method {dap['best_method_Halpha_6562.85_best_C01'][row]}")

# %% [markdown]
# ## 7. Your turn
#
# 1. Draw the map of [S II] 6716+6731 over Hα. *Hint: a list of names in `lt.line_ratio` is the sum of the lines.*
# 2. Where is He II 4686? Compare its map with that of [S II] 6716.
# 3. Draw the spectrum of another aperture. Is the model as good as in the brightest one?
#
# <details><summary><b>Solutions</b></summary>
#
# ```python
# # 1
# s2 = lt.line_ratio(dap, ['[SII]_6716.44', '[SII]_6730.82'], 'Halpha_6562.85')
# fig, ax = plt.subplots(figsize=(10, 8.5))
# lt.field_map(ax, dap, np.log10(s2), r'log [S II]/H$\alpha$', center=HELIX)
#
# # 2
# fig, axes = plt.subplots(1, 2, figsize=(18, 7.5))
# for ax, line in zip(axes, ('HeII_4685.68', '[SII]_6716.44')):
#     flux, e_flux = lt.values(dap, f'flux_{line}_best_C01'), lt.values(dap, f'e_flux_{line}_best_C01')
#     lt.field_map(ax, dap, np.where(flux > 3 * e_flux, flux, np.nan), f'log F({line})', log=True, center=HELIX)
#
# # 3
# row = 10                   # any other, and repeat the cell of Section 6 without the line of `row`
# ```
# </details>
#
# **Next:** [2. A nebula in detail](2_helix_nebula.ipynb), [3. Spectra and models](3_spectra_and_models.ipynb),
# [4. A galaxy with two exposures](4_m33_mosaic.ipynb), [5. The stars](5_stars.ipynb).
