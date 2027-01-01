"""Write the PDFs of the RSP templates without their spectra: python prepare_data.py TEMPLATES OUTDIR"""
import sys
from pathlib import Path

from astropy.io import fits

import lvmdap_tut as lt

if __name__ == '__main__':
    templates, out = sys.argv[1:]
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    with fits.open(templates) as hdus:
        new = fits.HDUList([fits.PrimaryHDU()])
        new[0].header['ORIGIN'] = (Path(templates).name, 'only the PDFs and the parameters')
        new.append(hdus['PARAMETERS'].copy())
        for name in ('PDF_TEFF_LOGG', 'PDF_TEFF_MET', 'PDF_TEFF_ALPHAM', 'PDF_MET_ALPHAM'):
            new.append(fits.ImageHDU(hdus[name].data.astype('float32'), hdus[name].header, name=name))
        new.writeto(out / lt.FILES['templates'], overwrite=True)
