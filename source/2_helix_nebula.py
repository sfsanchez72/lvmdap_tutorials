# %% [markdown]
# # 2. A nebula in detail: the Helix
#
# We continue with the Helix nebula of the first notebook. Here we:
#
# 1. add the apertures to obtain the integrated fluxes of the emission lines;
# 2. compare the different estimators of the flux;
# 3. estimate the dust attenuation and look at a tracer of the electron density;
# 4. measure the radial structure of the ionization.
#
# **Data:** exposure 4297 of the [SDSS DR20](https://www.sdss.org/dr20/) (DRP 1.2.0), analyzed with the DAP 2.1.6.

# %%
import matplotlib.pyplot as plt
import numpy as np

import lvmdap_tut as lt

lt.set_style()
HELIX = (337.4106, -20.8372)                        # center, degrees
dap = lt.read_dap(lt.get_file('helix'), estimators=('best', 'np', 'pek'))

# %% [markdown]
# ## 1. Integrated fluxes
#
# **The units.** The flux of the table is the light collected by one aperture (7 fibers), in $10^{-16}$ erg/s/cm$^2$. There are
# gaps between the fibers. If a fiber is missing, the DAP corrects the flux to that of a complete aperture. Then:
#
# * `integrated_fluxes` is the **sum over the apertures, without a correction for the gaps**;
# * the total flux of the field is approximately this sum divided by the covered fraction (~0.8), if the nebula is smooth;
# * the surface brightness is the flux divided by the area, `lt.aperture_area(dap)` (7 fibers of 979 arcsec$^2$).
#
# The line ratios do not depend on this. The errors are those of the noise only. The real ones are dominated by the flux
# calibration and by the subtraction of the sky. The nebula fills most of the field, and the background is not
# subtracted.

# %%
total = lt.integrated_fluxes(dap)
total['ratio'] = 100 * total['flux'] / total['flux'][total['line'] == 'Hbeta_4861.36'][0]
total['ratio'].info.format = '.1f'
for name in ('flux', 'e_flux', 'SN'):
    total[name].info.format = '.4g'
print(f'Covered fraction of the field: {lt.covered_fraction(dap):.2f}')
bright = total[total['SN'] > 100]
bright.sort('flux', reverse=True)
bright[:20].pprint(max_lines=-1)

# %% [markdown]
# **A test of the quality.** Two pairs of lines have a ratio fixed by the atomic physics: [O III] 5007/4959 = 2.98
# and [N II] 6583/6548 = 3.05 ([Storey & Zeippen 2000](https://ui.adsabs.harvard.edu/abs/2000MNRAS.312..813S)). The scatter
# in the figure is the real precision of the fluxes.

# %%
pairs = {'[O III] 5007/4959': ('[OIII]_5006.84', '[OIII]_4958.91', 2.98), '[N II] 6583/6548': ('[NII]_6583.45', '[NII]_6548.05', 3.05)}
fig, ax = plt.subplots(figsize=(10, 6))
for (label, (first, second, theory)), color in zip(pairs.items(), (lt.BLUE, lt.CORAL)):
    ratio = lt.line_ratio(dap, first, second, minimum=20) / theory
    ax.hist(ratio, bins=np.linspace(0.8, 1.2, 61), histtype='stepfilled', alpha=0.45, color=color, label=label)
    print(f'{label}: median {np.nanmedian(ratio) * theory:.3f} (theory {theory}), scatter {100 * np.nanstd(ratio[abs(ratio - 1) < 0.2]):.1f}%')
ax.axvline(1, color='0.3', ls='--')
ax.set(xlabel='Observed / theoretical ratio', ylabel='Number of apertures')
ax.legend()
plt.show()

# %% [markdown]
# ## 2. Which estimator?
#
# The DAP measures each line in three ways, and selects one (`best`):
#
# | Name | Method | When it is better |
# |---|---|---|
# | NP | weighted moments, without a model of the profile | isolated and bright lines |
# | PM | Gaussians with common kinematics, for groups of lines | intermediate cases (only in the full products) |
# | PEK | Gaussians, linked in velocity and width, for all the lines | blended and weak lines |
#
# The column `best_method_...` has the selection for each line and aperture. For bright lines all of them agree. For weak
# lines the differences are larger than the errors, and they give an idea of the systematic ones.

# %%
fig, axes = plt.subplots(1, 2, figsize=(18, 6.5), sharey=True)
for ax, line in zip(axes, ('Halpha_6562.85', 'HeII_4685.68')):
    np_flux, pek_flux = lt.values(dap, f'flux_{line}_C01'), lt.values(dap, f'flux_{line}_pek_C01')
    sn = pek_flux / lt.values(dap, f'e_flux_{line}_pek_C01')
    ok = (pek_flux > 0) & (sn > 1)
    ax.scatter(sn[ok], np_flux[ok] / pek_flux[ok], s=16, color=lt.BLUE, alpha=0.6)
    ax.axhline(1, color='0.3', ls='--')
    ax.set(xscale='log', ylim=(0, 2), xlabel='S/N (PEK)', title=line)
    methods, number = np.unique(np.asarray(dap[f'best_method_{line}_best_C01']).astype(str), return_counts=True)
    print(line, 'selected method:', dict(zip(methods.tolist(), number.tolist())))
axes[0].set_ylabel('F(NP) / F(PEK)')
plt.show()

# %% [markdown]
# ## 3. Dust and density
#
# Without dust, the ratio Hα/Hβ is ~2.86 (case B, $10^4$ K, low density; [Osterbrock & Ferland
# 2006](https://ui.adsabs.harvard.edu/abs/2006agna.book.....O)). The attenuation follows from the observed one. We use the
# law of [Cardelli et al. (1989)](https://ui.adsabs.harvard.edu/abs/1989ApJ...345..245C) with $R_V$=3.1, for which
# $A(H\beta)/A_V$=1.164 and $A(H\alpha)/A_V$=0.818. The negative values are apertures with errors larger than the attenuation, or
# with a different calibration of the blue and red arms. Do not set them to zero before averaging.
# **Do not interpret the high values at the edges**: with a limit in the S/N of the weak line (Hβ), the apertures with a
# high Hβ/Hα are lost before the others, and those that remain are biased.
#
# The ratio [S II] 6716/6731 traces the electron density. Its value at low densities is ~1.45, and it decreases with the
# density. Values above this limit are only noise. For real densities and temperatures use a code of atomic physics as
# [PyNeb](https://github.com/Morisset/PyNeb_devel).

# %%
balmer = lt.line_ratio(dap, 'Halpha_6562.85', 'Hbeta_4861.36', minimum=10)
a_v = 2.5 / (1.164 - 0.818) * np.log10(balmer / 2.86)
sulfur = lt.line_ratio(dap, '[SII]_6716.44', '[SII]_6730.82', minimum=10)

fig, axes = plt.subplots(1, 2, figsize=(18, 7.5))
lt.field_map(axes[0], dap, a_v, r'$A_V$ (mag)', cmap=lt.DIV, vmin=-1, vmax=1, center=HELIX)
lt.field_map(axes[1], dap, sulfur, '[S II] 6716/6731', center=HELIX)
plt.show()
print(f'Median A_V {np.nanmedian(a_v):.2f} mag, median [S II] ratio {np.nanmedian(sulfur):.2f}')

# %% [markdown]
# ## 4. Radial structure
#
# `radial_profile` returns the average in rings of 1 arcmin. The offsets include the factor cos(dec). We divide each profile by its
# maximum. The ions are ordered by their ionization potential: He II (54 eV) is in the center, then [O III] (35 eV), and
# [N II] and [S II] in the ring. [O I] 6300 is not used: at this velocity the bright sky line at the same wavelength
# is masked. For any line close to a sky line, look at the spectra first.

# %%
lines = {'He II 4686': 'HeII_4685.68', '[O III] 5007': '[OIII]_5006.84', r'H$\alpha$': 'Halpha_6562.85',
         '[N II] 6583': '[NII]_6583.45', '[S II] 6716': '[SII]_6716.44'}
fig, ax = plt.subplots(figsize=(11, 7))
for (label, line), color in zip(lines.items(), (lt.PURPLE, lt.BLUE, lt.GREEN, lt.CORAL, lt.GOLD)):
    r, mean, e_mean, number = lt.radial_profile(dap, lt.values(dap, f'flux_{line}_best_C01'), HELIX, step=1,
                                                error=lt.values(dap, f'e_flux_{line}_best_C01'))
    peak = np.nanmax(mean)
    ax.errorbar(r, mean / peak, yerr=e_mean / peak, color=color, marker='o', ms=8, label=label)
ax.axhline(0, color='0.6', lw=1)
ax.set(xlabel='Distance to the center (arcmin)', ylabel='Average flux / maximum')
ax.legend(ncol=2)
plt.show()

# %% [markdown]
# ## 5. Save your results
#
# Select the columns that you need. The table with all of them has thousands.

# %%
columns = ['id', 'ra', 'dec', 'HVCOR'] + [f'{q}_{line}_best_C01' for line in lines.values() for q in ('flux', 'e_flux')]
dap[columns].write('helix_lines.ecsv', overwrite=True)
print('Columns:', len(columns))

# %% [markdown]
# ## Exercises
#
# 1. Repeat Section 4 with `sigma_kms_[OIII]_5006.84_best_C01`. Where is the line broader? Why?
# 2. The integrated ratio Hα/Hβ is dominated by the brightest apertures. Compare its $A_V$ with the median of the map.
# 3. Estimate the total luminosity in Hα, for a distance of 200 pc. Which corrections are needed?
