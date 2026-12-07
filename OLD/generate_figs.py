import glob
import os

import matplotlib
matplotlib.use("Agg")                      # render to file only, never open a window
import matplotlib.pyplot as plt
import numpy as np
import astropy.io.fits as pf
from astropy import constants as const

# ---------- settings ----------
STAR = "SS_Lep"
PLOT_DIR = "plots"
N_LINES = 40                               # number of strongest lines used
V_MIN, V_MAX, N_V = -100.0, 100.0, 400     # trial velocities in km/s (step 0.5 km/s)
C = const.c.value / 1000                   # km/s

os.makedirs(PLOT_DIR, exist_ok=True)


# ---------- functions ----------
def wavelength_grid(spec, header):
    ref_pix = int(header["CRPIX1"]) - 1
    ref_val = float(header["CRVAL1"])
    ref_del = float(header["CDELT1"])
    n = spec.shape[0]
    ln_wave = ref_val + (np.arange(n) - ref_pix) * ref_del
    return np.exp(ln_wave), header["BJD"]


def cost_curve(v_values, lines, wavelengths, spec):
    """Mean flux at the Doppler-shifted line positions, for every trial velocity."""
    cost = np.full(len(v_values), np.nan)
    for k, v in enumerate(v_values):
        shifted = lines * (1 + v / C)
        ok = (shifted > wavelengths[0]) & (shifted < wavelengths[-1])
        if ok.any():
            cost[k] = np.mean(np.interp(shifted[ok], wavelengths, spec))
    return cost


def refine_minimum(v_values, cost):
    """Grid minimum, refined with a parabola. Also reports if it sits on the edge."""
    i = np.nanargmin(cost)
    if i < 3 or i > len(v_values) - 4:
        return v_values[i], True
    sel = slice(i - 3, i + 4)
    a, b, _ = np.polyfit(v_values[sel], cost[sel], 2)
    if a <= 0:                             # parabola opens the wrong way, don't trust it
        return v_values[i], False
    return -b / (2 * a), False


# ---------- load line list ----------
lines, weights = np.loadtxt(f"{STAR}/LijnLijst.txt", usecols=(0, 1), unpack=True)
strong_lines = lines[np.argsort(weights)[::-1]][:N_LINES]

datalist = sorted(glob.glob(f"{STAR}/*.fits"))
v_trial = np.linspace(V_MIN, V_MAX, N_V)

# ---------- one loop over all spectra ----------
results = []                               # (idx, JD, v)
for idx, path in enumerate(datalist):
    spec = pf.getdata(path)
    header = pf.getheader(path)
    wavelengths, JD = wavelength_grid(spec, header)

    cost = cost_curve(v_trial, strong_lines, wavelengths, spec)
    v_best, at_edge = refine_minimum(v_trial, cost)
    if at_edge:
        print(f"WARNING: file {idx} ({path}): minimum at edge of range, widen V_MIN/V_MAX")

    results.append((idx, JD, v_best))

    # figure per file: cost curve + spectrum with the lines at the best v
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4))
    ax1.plot(v_trial, cost)
    ax1.axvline(v_best, color="r")
    ax1.set_xlabel("trial v (km/s)")
    ax1.set_ylabel("mean flux at shifted lines")
    ax1.set_title(f"idx {idx}, v = {v_best:.1f} km/s")

    ax2.plot(wavelengths, spec, lw=0.5)
    ax2.vlines(strong_lines * (1 + v_best / C), spec.min(), spec.max(),
               colors="r", alpha=0.4, lw=0.8)
    ax2.set_xlabel("wavelength (Å)")
    ax2.set_ylabel("flux")

    fig.tight_layout()
    fig.savefig(f"{PLOT_DIR}/{idx:03d}_{JD:.4f}.png", dpi=120)
    plt.close(fig)                         # free memory, nothing shown on screen

# ---------- v(t) ----------
results = np.array(results)
order = np.argsort(results[:, 1])          # sort by time, not by filename
t = results[order, 1]
v = results[order, 2]
t = t - t.min()

np.savetxt(f"{PLOT_DIR}/v_vs_t.txt", np.column_stack((t, v)),
           header="t (days since first obs), v (km/s)")

fig, ax = plt.subplots()
ax.plot(t, v, "o")
ax.set_xlabel("t (days)")
ax.set_ylabel("v_rad (km/s)")
fig.savefig(f"V_versus_t_{STAR}.png", dpi=150)
plt.close(fig)
