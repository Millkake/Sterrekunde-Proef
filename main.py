# Standaard Python bibliotheek
import glob

# Te Installeren
import astropy.io.fits as pf
import numpy as np
from scipy import interpolate
import matplotlib.pyplot as plt

from astropy import constants as const


FILE_PATH = r'SS_Lep\00511825_HRF_OBJ_ext_CosmicsRemoved_log_merged_cf.fits'
LIJN_LIJST = r'SS_Lep/LijnLijst.txt'
lijn_lijst = np.loadtxt(LIJN_LIJST)
print(lijn_lijst[:,])



spec = pf.getdata(FILE_PATH)
header = pf.getheader(FILE_PATH)

ref_pix = int(header['CRPIX1']) - 1
ref_val = float(header['CRVAL1'])
ref_del = float(header['CDELT1'])
JD = header['BJD']
unitx = header['CTYPE1']

numberpoints = spec.shape[0]

# Maak een golflengtegrid aan
wavelengthbegin = ref_val - ref_pix*ref_del
wavelengthend = wavelengthbegin + (numberpoints-1)*ref_del
wavelengths = np.linspace(wavelengthbegin,wavelengthend,numberpoints)
wavelengths = np.exp(wavelengths)

fig, ax = plt.subplots()

ax.plot(wavelengths, spec)
plt.show()