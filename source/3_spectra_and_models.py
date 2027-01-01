# %% [markdown]
# # 3. Spectra and models
#
# The DAP writes two files for each exposure: the **DAP file** with the measurements, and the **MODEL file** with the
# spectra. This notebook shows how to read the second one, and how to use it to check a fit and to prepare your own
# analysis.
#
# | Plane | Content |
# |---|---|
# | `org_spec` | observed spectrum |
# | `model_spec` | model of the stellar continuum |
# | `gas_model_best_C01` | model of the emission lines, main component |
# | `gas_model_best_C02`, `gas_model_forced_C02` | second component. Only if it is detected. The forced one is not included in the total model |
#
# The extensions `ERROR` and `MASK` are the error and the masked pixels used in the fit. All the others are calculated:
#
# * total model = `model_spec` + `gas_model_best_C01` + `gas_model_best_C02`;
# * residual = `org_spec` - total model;
# * spectrum without gas = `org_spec` - models of the gas;
# * spectrum without stars = `org_spec` - `model_spec`.
#
# The model is that of the light in the detector: it includes the redshift, the width of the lines and the resolution.

# %%
import matplotlib.pyplot as plt
import numpy as np

import lvmdap_tut as lt

lt.set_style()
dap = lt.read_dap(lt.get_file('helix'))
model_file = lt.get_file('helix_model')
rows = lt.model_rows(model_file)
if rows is None:                                    # complete file, with the same rows as the table
    rows = np.arange(len(dap))
wave, planes = lt.read_model(model_file, rows)
print(f'{len(rows)} spectra of {len(dap)}. Planes: {list(planes)}')
print(f'Wavelength {wave[0]:.0f}-{wave[-1]:.0f} A, step {wave[1] - wave[0]:.1f} A')

# %% [markdown]
# The spectra are in the same order as the rows of the table. **Do not match the files by the number of the fiber.** The file
# of a frame without binning needs >1 GB of memory. In that case read only some rows: `lt.read_model(file, [10, 25])`.
#
# ## 1. One spectrum
#
# The function draws the observed spectrum, the models and the residual divided by the error. We select one aperture with a
# star, and one with bright nebular emission.

# %%
def total_model(planes):
    """Return the model of the stars and of all the detected components of the gas."""
    gas = [np.nan_to_num(planes[name]) for name in ('gas_model_best_C01', 'gas_model_best_C02') if name in planes]
    return planes['model_spec'] + sum(gas)          # NaN in the masked pixels


def plot_spectrum(k, limits=(3650, 9500), scale=1.0):
    """Draw the spectrum number k, its model, and the residual in units of the error."""
    window = (wave > limits[0]) & (wave < limits[1])
    observed, model = planes['org_spec'][k], total_model(planes)[k]
    fig, axes = plt.subplots(2, 1, figsize=(17, 8.5), sharex=True, height_ratios=(3, 1))
    axes[0].plot(wave[window], observed[window], color='0.45', lw=1.2, label='observed')
    axes[0].plot(wave[window], model[window], color=lt.CORAL, lw=1.4, label='stars + gas')
    axes[0].plot(wave[window], planes['model_spec'][k][window], color=lt.BLUE, lw=1.8, label='stars')
    top = np.nanpercentile(model[window], 99.9) * 1.1 * scale
    axes[0].set(ylabel=r'Flux ($10^{-16}$ erg/s/cm$^2$/$\AA$)', ylim=(-0.05 * top, top), title=f"Aperture {dap['id'][rows[k]]}")
    axes[0].legend(ncol=3)
    residual = np.where(planes['mask'][k], np.nan, (observed - model) / planes['error'][k])
    axes[1].plot(wave[window], residual[window], color='0.45', lw=0.8)
    axes[1].axhspan(-3, 3, color=lt.GOLD, alpha=0.3)
    axes[1].set(xlabel=r'Wavelength ($\AA$)', ylabel='Residual / error', ylim=(-10, 10), xlim=limits)
    plt.show()


star = int(np.nanargmax(lt.values(dap, 'med_flux_st')[rows]))
nebula = int(np.nanargmax(lt.values(dap, 'flux_Halpha_6562.85_best_C01')[rows]))
plot_spectrum(star)
plot_spectrum(nebula, scale=0.05)

# %% [markdown]
# In the second case the vertical axis is limited to 5% of the maximum, to see the weak lines. In the bright lines the
# residuals are many times the error of the noise, although they are a small fraction of the flux. Then a large $\chi^2$
# does not always mean a wrong flux.
#
# ## 2. The spectrum of the gas
#
# We subtract the stars and we add several spectra. This is the best way to detect weak lines. We add 20 apertures in the
# ring, and we look for the auroral line [N II] 5755, a tracer of the electron temperature. The second panel shows He I 6678
# and [S II] 6716,6731.

# %%
halpha = lt.values(dap, 'flux_Halpha_6562.85_best_C01')[rows]
clean = np.asarray(dap['gaia_star'])[rows] <= 0          # without known stars in the aperture
brightest = np.argsort(-np.where(clean, np.nan_to_num(halpha), -np.inf))[:20]
gas = np.nansum((planes['org_spec'] - planes['model_spec'])[brightest], axis=0)
gas_model = np.nansum((total_model(planes) - planes['model_spec'])[brightest], axis=0)

fig, axes = plt.subplots(1, 2, figsize=(18, 6))
for ax, limits in zip(axes, ((5730, 5780), (6660, 6750))):
    window = (wave > limits[0]) & (wave < limits[1])
    ax.step(wave[window], gas[window], where='mid', color='0.35', label='observed - stars')
    ax.plot(wave[window], gas_model[window], color=lt.CORAL, label='model of the gas')
    ax.set(xlabel=r'Wavelength ($\AA$)', xlim=limits)
axes[0].set_ylabel(r'Flux ($10^{-16}$ erg/s/cm$^2$/$\AA$)')
axes[0].legend(loc='upper left')
plt.show()

# %% [markdown]
# ## 3. Check a flux by yourself
#
# The flux of the table should be similar to the sum of the pixels of the line in the spectrum without stars. We use a
# window of ±6 Å around [O III] 5007, and the continuum of the sides. The observed wavelength is
# $\lambda_0(1+v/c)$, with $v$ as given in the table, **without** `HVCOR`.

# %%
rest = 5006.84
flux = lt.values(dap, 'flux_[OIII]_5006.84_best_C01')[rows]
velocity = np.nan_to_num(lt.values(dap, 'vel_[OIII]_5006.84_best_C01')[rows])
residual = planes['org_spec'] - planes['model_spec']
distance = np.abs(wave - rest * (1 + velocity[:, None] / lt.C_KMS))
sides = np.nanmedian(np.where((distance > 12) & (distance < 25), residual, np.nan), axis=1)
direct = np.nansum(np.where(distance < 6, residual - sides[:, None], 0), axis=1) * (wave[1] - wave[0])

fig, ax = plt.subplots(figsize=(8.5, 7))
ax.scatter(direct, flux / direct, color=lt.BLUE, s=45, edgecolor='white')
ax.axhline(1, color='0.3', ls='--')
ax.set(xscale='log', ylim=(0.8, 1.2), xlabel='Sum of the pixels', ylabel='Flux of the DAP / sum of the pixels')
plt.show()
print(f'Median ratio {np.nanmedian(flux / direct):.3f}')

# %% [markdown]
# ## What else?
#
# * To generate the models for other combinations of parameters, from the DAP file only, use the command
#   `lvm-dap-gen-out-mod` of the complete package. There is an example in the notebooks of the
#   [repository](https://github.com/sdss/lvmdap).
# * To measure other lines, start from `org_spec - model_spec`.
#
# **Exercise.** Which apertures have the worst fits? Order them by the median of |residual / error|, and draw the first one.
