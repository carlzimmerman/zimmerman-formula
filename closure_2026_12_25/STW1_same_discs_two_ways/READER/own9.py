"""STW1, the reader's own check: the shares of lines found, the Hubble constant of FASHI's distances, star-mass shifts, small sums. Writes nothing."""
import os; import numpy as np, pandas as pd, math
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))) + "/_external_data/"; f = pd.read_csv(R + "fashi_dr2_2026_10_18/fashi_dr2.csv"); f.columns = [c.strip() for c in f.columns]; KM = 299792.458
for a, b in ((9.5, 10.5), (9, 11)):
    s = (f.snr >= a) & (f.snr < b); print(f"signal to noise {a} to {b}: listed share of lines found, middle: " + ", ".join(f"{lo}-{hi} km/s {np.nanmedian(f.completeness[s & (f.W_50 >= lo) & (f.W_50 < hi)]):.2f} (mean {np.nanmean(f.completeness[s & (f.W_50 >= lo) & (f.W_50 < hi)]):.2f})" for lo, hi in ((100, 170), (250, 350))))
z = f.z_opt.values; D = f.distance.values
def lum(z, H, om=.3): 
    g = np.linspace(0, 1, 101)[None] * z[:, None]; return (1 + z) * KM / H * np.trapz(1 / np.sqrt(om * (1 + g) ** 3 + 1 - om), g, axis=1)
for lo, hi in ((.02, .03), (.03, .045), (.045, .06), (.06, .085)):
    k = (z >= lo) & (z < hi) & (D > 0); u = lum(z[k], 100.); print(f"z {lo} to {hi}: Hubble constant that turns z into FASHI's distance, luminosity distance {np.median(100 * u / D[k]):.1f}; plain cz / D {np.median(KM * z[k] / D[k]):.1f}")
l = lambda a, b: math.log10(a / b)
print("steps, dex: SPARC to wide, FASHI on 70", round(l(.824, .546), 3), "| on 74", round(l(.824, .517), 3), "| mended", round(l(.824, .641), 3), "-> gone", round(1 - l(.824, .641) / l(.824, .517), 2), "of it; against the 0.17 on PLG1's page", round(1 - l(.824, .641) / l(.824, .551), 2))
print("the 63:", round(l(.762, .517), 3), round(l(.762, .641), 3), "gone", round(1 - l(.762, .641) / l(.762, .517), 2)); print("new discs, like for like: gone first", round(1 - .108 / .240, 2), "second", round(1 - .101 / .241, 2), "; PLG1's own discs, first program", round(1 - .168 / .274, 2))
print("kappa as frozen", 8.141 / 9.3603 / 2, 8.20 / 9.3603 / 2, "alt", 8.141 / 11.312 / 2, "| three times", 9.335 / 9.3603 / 2, 9.335 / 11.312 / 2)
print("L1's allowed error: frozen 0.197 / 0.193 for 0.20; law less speeds on the mended list, dex:", round(l(9.3603, 7.561), 3), round(l(11.312, 7.561), 3))
