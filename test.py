# Standaard Python bibliotheek
import glob
import astropy.io.fits as pf
import numpy as np
from scipy import interpolate
import matplotlib.pyplot as plt
from astropy import constants as const


sternaam = "SS_Lep"  # Vul hier de naam van de ster in

# Maak een lijst van alle spectra. Data is in FITS format
datalist = sorted(glob.glob(f"{sternaam}/*.fits"))
if not datalist:
    raise FileNotFoundError(f"Geen .fits bestanden gevonden in map '{sternaam}'.")

# Inlezen van de spectrale lijnen. De golflengte is in rust en in lucht (niet vacuüm)
inputfile = "LijnLijst.txt"
lines, weights = np.loadtxt(inputfile, usecols=(0, 1), unpack=True)


def sort_op_basis_van_andere_lijst(key_list, te_sorteren, reverse=False):
    tuples = [(key_list[i], te_sorteren[i]) for i in range(len(key_list))]
    sorted_tuples = sorted(tuples, key=lambda x: x[0], reverse=reverse)
    return [i[1] for i in sorted_tuples]


# Neem een willekeurig spectrum als voorbeeld (of het laatste als er minder dan 21 zijn)
# spec = intensiteit/flux
# header laadt de metadata in (o.a. datum van de observatie, golflengte-as...)
voorbeeld_idx = 20 if len(datalist) > 20 else 0
spec = pf.getdata(datalist[voorbeeld_idx])
header = pf.getheader(datalist[voorbeeld_idx])


def golflengte_grid(spec, header):
    # Lees meta-data
    ref_pix = int(header["CRPIX1"]) - 1  # index van de referentiepixel
    ref_val = float(header["CRVAL1"])  # ln(golflengte) van de referentiepixel
    ref_del = float(header["CDELT1"])  # breedte van de pixel in eenheid van CRVAL1
    JD = header.get("BJD", None)  # datum van de waarneming in Juliaanse dagen
    unitx = header.get("CTYPE1", "")

    numberpoints = spec.shape[0]

    # Maak een golflengtegrid aan
    wavelengthbegin = ref_val - ref_pix * ref_del
    wavelengthend = wavelengthbegin + (numberpoints - 1) * ref_del
    wavelengths = np.linspace(wavelengthbegin, wavelengthend, numberpoints)
    wavelengths = np.exp(wavelengths)

    return wavelengths, JD, unitx


wavelengths, JD, unitx = golflengte_grid(spec, header)


def find_nearest(array, value):
    array = np.asarray(array)
    idx = (np.abs(array - value)).argmin()
    return idx


def shift_lines(lines, shift):
    return [i + shift for i in lines]


def compute_score(lines, wavelengths, spec):
    cost = 0.0
    for line in lines:
        nearest_idx = find_nearest(wavelengths, line)
        val = spec[nearest_idx]
        cost += val**2
    return cost


def run(min_shift, max_shift, step, lines, wavelengths, spec):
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


# Selecteer de 100 lijnen met het hoogste gewicht
te_shiften_lines = sort_op_basis_van_andere_lijst(weights, lines, reverse=True)[:100]

max_shift = max(wavelengths) - max(te_shiften_lines)
costs, shifts = run(
    min_shift=0,
    max_shift=max_shift,
    step=10,
    lines=te_shiften_lines,
    wavelengths=wavelengths,
    spec=spec,
)

# Zoek de shift met de laagste cost (gebruik np.argmax(costs) bij emissielijnen/maxima)
best_idx = int(np.argmin(costs))
best_shift = shifts[best_idx]
print(f"Beste shift: {best_shift} (laagste cost: {costs[best_idx]})")

shifted_lines = shift_lines(te_shiften_lines, best_shift)

## PLOTTING
fig, ax = plt.subplots(2, 1, figsize=(10, 8))



print("min/max wavelengths:", np.min(wavelengths), np.max(wavelengths))
print("min/max te_shiften_lines:", np.min(te_shiften_lines), np.max(te_shiften_lines))
print("max_shift:", max_shift)
print("eerste 5 shifts:", shifts[:5])
print("eerste 5 costs:", costs[:5])
print("min cost:", np.min(costs), "max cost:", np.max(costs))





ymax = max(4500, float(np.max(spec)))
ax[0].plot(wavelengths, spec, label="Spectrum")
ax[0].vlines(te_shiften_lines, ymin=0, ymax=ymax, color="red", alpha=0.5, label="Originele lijnen")
ax[0].vlines(shifted_lines, ymin=0, ymax=ymax, color="black", linestyle="--", label="Verschoven lijnen")
ax[0].set_xlabel("Golflengte")
ax[0].set_ylabel("Intensiteit")
ax[0].legend()

ax[1].plot(shifts, costs, label="Cost")
ax[1].axvline(best_shift, color="black", linestyle="--", label=f"Beste shift ({best_shift})")
ax[1].set_xlabel("Shift")
ax[1].set_ylabel("Cost")
ax[1].legend()

plt.tight_layout()
plt.show()