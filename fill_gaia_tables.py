"""Add the Gaia tables to a finished DAP file, when the Gaia archive did not answer during the analysis (GAIASTAT = failed).

    python fill_gaia_tables.py FRAME DAP_FILE MODEL_FILE TEMPLATES CACHE_DIR OUTPUT

It needs the LVM-DAP 2.1.6, and uses its own function. Only the columns and the extensions of Gaia change: no fit uses this catalog.
"""
import sys
from types import SimpleNamespace

import numpy as np
from astropy.io import fits
from astropy.table import Table, vstack
from lvmdap import gaia_live
from lvmdap._cmdline.dap import dap_info_table

SCALE = 1e16                                              # flux scale of the DAP

if __name__ == '__main__':
    frame, dap_file, model_file, templates, cache, output = sys.argv[1:]
    with fits.open(model_file) as hdus:
        flux, stellar = (np.asarray(hdus[0].data[k], float) * SCALE for k in (0, 1))
        error = np.asarray(hdus['ERROR'].data, float) * SCALE
        wave = hdus[0].header['CRVAL1'] + hdus[0].header['CDELT1'] * np.arange(flux.shape[1])
    with fits.open(dap_file) as hdus:
        header = hdus[0].header
        options = SimpleNamespace(**{**gaia_live.SETTINGS, 'gaia_cache_dir': cache}, lvm_file=frame, output_path=cache)
        columns, extensions, info = gaia_live.annotate(
            options, Table(hdus['PT'].data), wave, flux, error, np.asarray(hdus['BADPIX'].data) > 0, SCALE,
            f"{header['DAP_VER']}+{header['DAP_SHA']}", stellar=stellar, rsp_file=templates)
        if info['gaia_status'] == 'failed':
            sys.exit(f"The Gaia archive did not answer: {info['gaia_error']}")
        gaia_live.write_header(header, info)
        header.add_history('Gaia tables added after the fit: the archive was not available during the run')
        for name, values in columns.items():
            hdus['PT'].data[name] = values
        for extension in extensions:
            hdus[extension.name] = extension
        table = Table(hdus['INFO'].data)
        keep = np.array([str(name).strip() not in info for name in table['param']])
        new = fits.BinTableHDU(vstack([table[keep], dap_info_table(info)]), name='INFO')
        if 'REPLAY' in hdus['INFO'].header:
            new.header['REPLAY'] = hdus['INFO'].header['REPLAY']
        hdus['INFO'] = new
        hdus.writeto(output, overwrite=True)
