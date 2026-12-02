# Standaard Python bibliotheek
import glob

# Te Installeren
import astropy.io.fits as pf
import numpy as np
from scipy import interpolate
import matplotlib.pyplot as plt

from astropy import constants as const


spec = pf.getdata('SS_Lep\00511825_HRF_OBJ_ext_CosmicsRemoved_log_merged_cf.fits')
header = pf.getheader('SS_Lep\00511825_HRF_OBJ_ext_CosmicsRemoved_log_merged_cf.fits')

ref_pix = int(header['CRPIX1']) - 1
ref_val = float(header['CRAVAL1'])
ref_del = float(header['CDELT1'])
JD = header['BJD']
