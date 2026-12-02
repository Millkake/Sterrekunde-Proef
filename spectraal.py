# Standaard Python bibliotheek
import glob

# Te Installeren
import astropy.io.fits as pf
import numpy as np
from scipy import interpolate
import matplotlib.pyplot as plt

from astropy import constants as const


sternaam = 'SS_Lep' # Vul hier de naam van de ster in

# Maak een lijst van alle spectra. Data is in FITS format
datalist = glob.glob("%s/*.fits" %sternaam)
datalist.sort()
print(datalist)


# Inlezen van de spectrale lijnen. De goflengte is in rust en in lucht (niet vacuum)
inputfile = "LijnLijst.txt" #sternaam
lines,weights = np.loadtxt(inputfile,usecols=(0,1),unpack=True)

sorted_weights = weights.sort()

# Neem een willekeurig spectrum als voorbeeld
# Spec = intensiteit
# Header laadt de metadata in (o.a. wie de waarnemer was, datum van de observatie...)
spec = pf.getdata(datalist[20])
header = pf.getheader(datalist[20])

def golflengte_grid(spec, header):

    # Lees meta-data
    ref_pix = int(header['CRPIX1'])-1   # index van de referentiepixel
    ref_val = float(header['CRVAL1'])   # ln(golflengte) van de referentiepixel
    ref_del = float(header['CDELT1'])   # breedte van de pixel in eenheid van CRVAL1
    JD = header['BJD']  # datum van de waarneming in Juliaanse dagen
    unitx = header['CTYPE1']

    numberpoints = spec.shape[0]

    # Maak een golflengtegrid aan
    wavelengthbegin = ref_val - ref_pix*ref_del
    wavelengthend = wavelengthbegin + (numberpoints-1)*ref_del
    wavelengths = np.linspace(wavelengthbegin,wavelengthend,numberpoints)
    wavelengths = np.exp(wavelengths)

    return wavelengths, JD, unitx


wavelengths, JD, unitx = golflengte_grid(spec, header)



fig, ax = plt.subplots(2,1)

ax[0].plot(wavelengths, spec)


plt.show()