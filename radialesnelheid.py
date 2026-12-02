# Standaard Python bibliotheek
import glob
import astropy.io.fits as pf
import numpy as np
from scipy import interpolate
import matplotlib.pyplot as plt
from astropy import constants as const


sternaam = 'SS_Lep' # Vul hier de naam van de ster in

# Maak een lijst van alle spectra. Data is in FITS format
datalist = glob.glob("%s/*.fits" %sternaam)


# Inlezen van de spectrale lijnen. De goflengte is in rust en in lucht (niet vacuum)
inputfile = "LijnLijst.txt" #sternaam
lines,weights = np.loadtxt(inputfile,usecols=(0,1),unpack=True)


def sort_op_basis_van_andere_lijst(key_list, te_sorteren):
    tuples = [(key_list[i], te_sorteren[i]) for i in range(len(key_list))]
    sorted_tuples = sorted(
        tuples, 
        key=lambda x: x[0]
    )
    l = [i[0] for i in sorted_tuples]
    return l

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


def find_nearest(array, value):
    array = np.asarray(array)
    idx = (np.abs(array-value)).argmin()
    return idx

def shift_lines(lines, shift):
    return [i + shift for i in lines]

def compute_score(lines, wavelengths, spec):
    cost = 0
    for line in lines:
        nearest_idx = find_nearest(wavelengths, line)
        val = spec[nearest_idx]
        cost+= val**2

    return cost


def run(min_shift, max_shift, step, lines, wavelengths, spec, live_plot=True):
    costs = []
    shifts = []
    shift = min_shift

    while shift <= max_shift:
        geshifte_lines = shift_lines(lines, shift)
        score = compute_score(geshifte_lines, wavelengths, spec)

        shifts.append(shift)
        costs.append(score)

        shift += step

    return costs, shifts

te_shiften_lines = sort_op_basis_van_andere_lijst(weights, lines)[:100]

costs, shifts = run(min_shift=0, max_shift=max(wavelengths) - max(lines), step=10, lines=te_shiften_lines, wavelengths=wavelengths, spec=spec)
shifts_sorted = sort_op_basis_van_andere_lijst(costs, te_shiften_lines)
print(shifts_sorted[0])



## PLOTTING
fig, ax = plt.subplots(2,1)

ax[0].plot(wavelengths, spec)
ax[0].vlines(te_shiften_lines, ymin=0, ymax=4500, color='red')
ax[0].vlines([i + min(shifts_sorted) for i in te_shiften_lines], ymin=0, ymax=4500, color='black')



plt.show()