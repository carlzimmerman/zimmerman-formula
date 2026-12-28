"""WCP1: the program against the pilot survey's own published curves, on the raw cubes already on disk.
python3 -B wcp1_pilot.py run <part 0..5>  |  word.   Stops unless FROZEN_CRITERIA.md and the programs are committed and unchanged.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, csv, json, glob, subprocess; os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
import numpy as np, wcp1_fit as F
from astropy.io import fits
H = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(H, "..", "..", "_external_data", "swi3", "wallaby"); W = os.path.join(H, "..", "..", "..", "_external_data", "wallaby_dr2"); num = lambda s: np.array([float(x) for x in s.strip("[] ").split(",")])
for f in ("FROZEN_CRITERIA.md", "wcp1_fit.py", "wcp1_pilot.py"):
    if subprocess.run(["git", "-C", H, "ls-files", "--error-unmatch", f], capture_output=True).returncode or subprocess.run(["git", "-C", H, "diff", "--quiet", "HEAD", "--", f]).returncode: sys.exit("not committed: " + f)
K = {r["name"].split()[1]: r for r in csv.DictReader(open(os.path.join(W, "wallaby_dr2_kinematic_catalogue.csv")))}; S = {r["name"].split()[1]: r for r in csv.DictReader(open(os.path.join(W, "wallaby_dr2_source_catalogue.csv")))}
C = {}
for p in sorted(glob.glob(os.path.join(D, "*_cube.fits"))): C[os.path.basename(p)[8:22]] = p                       # two releases of one galaxy: the later one
N = [n for n in sorted(C) if n in K and n in S]
if sys.argv[1] == "run":
    for n in N[int(sys.argv[2])::6]:
        d, h = fits.getdata(C[n]), fits.getheader(C[n]); d = np.squeeze(d); fr = h["CRVAL3"] + (np.arange(d.shape[0]) + 1 - h["CRPIX3"]) * h["CDELT3"]; ra, de = float(S[n]["ra"]), float(S[n]["dec"])
        x = h["CRPIX1"] - 1 + ((ra - h["CRVAL1"] + 180) % 360 - 180) * (np.cos(h["CRVAL2"] * F.D2R) if "CAR" not in h["CTYPE1"] else 1) / h["CDELT1"]; y = h["CRPIX2"] - 1 + (de - h["CRVAL2"]) / h["CDELT2"]
        if not (0 <= x < d.shape[2] and 0 <= y < d.shape[1]):
            from astropy.wcs import WCS; x, y = [float(q) for q in WCS(h).celestial.all_world2pix(ra, de, 0)]
        o = F.fit(d, fr, at=(x, y)); json.dump(dict(name=n, o=o), open(os.path.join(H, "pilot_%s.json" % n), "w"))
else:
    T = []; print("cubes on disk with a published curve:", len(N))
    for n in N:
        o = json.load(open(os.path.join(H, "pilot_%s.json" % n)))["o"]; k = K[n]
        if not o["ok"]: print("%s  not fitted: %s" % (n, o["why"])); continue
        R, V, ip = num(k["Rad"]), num(k["Vrot_model"]), float(k["Inc_model"]); l = o["last"]; r = min(o["r"][l], R[-1]); v = F.at_radius(o, r); w = np.interp(r, R, V); use = o["nr"] >= 4 and l >= 3 and 30 <= o["inc"] <= 85
        a, b = np.log10(v / w), np.log10(v * np.sin(o["inc"] * F.D2R) / (w * np.sin(ip * F.D2R))); print("%s %s rings %2d reach %3.0f (theirs %3.0f) tilt %4.1f (theirs %4.1f) speed %5.1f (theirs %5.1f) miss %+.3f before tilt %+.3f chi2 %.2f flag %s" % (n, "USED" if use else "out ", o["nr"], o["r"][l], R[-1], o["inc"], ip, v, w, a, b, o["chi2"], k["QFlag_model"]))
        if use: T.append((a, b, o["inc"] - ip, np.log10(w)))
    T = np.array(T); mad = lambda x: 1.4826 * np.median(abs(x - np.median(x))); m, s, m2, s2, bad = np.median(T[:, 0]), mad(T[:, 0]), np.median(T[:, 1]), mad(T[:, 1]), (abs(T[:, 0]) > .15).mean()
    print("used %d | speed: middle %+.3f scatter %.3f | before the tilt: middle %+.3f scatter %.3f | tilt: middle %+.1f scatter %.1f deg | off by more than 0.15: %.0f per cent" % (len(T), m, s, m2, s2, np.median(T[:, 2]), mad(T[:, 2]), 100 * bad))
    print("WORD:", "TOO FEW" if len(T) < 15 else "GIVES THE CURVES BACK" if abs(m) <= .02 and s <= .05 and abs(m2) <= .015 and s2 <= .04 and bad <= .10 else "DOES NOT GIVE THE CURVES BACK")
