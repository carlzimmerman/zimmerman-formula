"""WCP2: the mended program against the pilot survey's published curves.
python3 -B wcp2_pilot.py old <name> ...            galaxies WCP1 used already: to build on, never a check
python3 -B wcp2_pilot.py run <part 0..5> | word    the 30 of wcp2_list.csv; stops unless rules, list and programs are committed and unchanged
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, csv, json, glob, subprocess; os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
import numpy as np, wcp2_fit as F
from astropy.io import fits
from astropy.wcs import WCS
H = os.path.dirname(os.path.abspath(__file__)); X = os.path.join(H, "..", "..", "_external_data"); W = os.path.join(X, "..", "..", "_external_data", "wallaby_dr2"); num = lambda s: np.array([float(x) for x in s.strip("[] ").split(",")]); mad = lambda x: 1.4826 * np.median(abs(x - np.median(x)))
K, S = ({r["name"].split()[1]: r for r in csv.DictReader(open(os.path.join(W, "wallaby_dr2_%s_catalogue.csv" % c)))} for c in ("kinematic", "source"))
def one(n, p):
    h = fits.getheader(p); d = np.squeeze(fits.getdata(p)); fr = h["CRVAL3"] + (np.arange(d.shape[0]) + 1 - h["CRPIX3"]) * h["CDELT3"]; x, y = [float(q) for q in WCS(h).celestial.all_world2pix(float(S[n]["ra"]), float(S[n]["dec"]), 0)]; return F.fit(d, fr, at=(x, y))
def line(n, o):
    k = K[n]
    if not o["ok"]: print("%s  not fitted: %s" % (n, o["why"])); return None
    R, V, ip = num(k["Rad"]), num(k["Vrot_model"]), float(k["Inc_model"]); l = o["last"]; r = min(o["r"][l], R[-1]); v = F.at_radius(o, r); w = np.interp(r, R, V); use = o["nr"] >= 4 and l >= 3 and 30 <= o["inc"] <= 85; a, b = np.log10(v / w), np.log10(v * np.sin(o["inc"] * F.D2R) / (w * np.sin(ip * F.D2R)))
    print("%s %s rings %2d cut %d reach %3.0f (theirs %3.0f) tilt %4.1f (theirs %4.1f) speed %5.1f (theirs %5.1f) miss %+.3f before tilt %+.3f chi2 %.2f" % (n, "USED" if use else "out ", o["nr"], o["cut"], o["r"][l], R[-1], o["inc"], ip, v, w, a, b, o["chi2"]), flush=True); return (a, b, o["inc"], ip) if use else None
if sys.argv[1] == "old":
    for n in sys.argv[2:]: o = one(n, sorted(glob.glob(os.path.join(X, "swi3", "wallaby", "WALLABY_%s_*_cube.fits" % n)))[-1]); line(n, o)
    sys.exit()
for f in ("FROZEN_CRITERIA.md", "wcp2_fit.py", "wcp2_pilot.py", "wcp2_list.csv"):
    if subprocess.run(["git", "-C", H, "ls-files", "--error-unmatch", f], capture_output=True).returncode or subprocess.run(["git", "-C", H, "diff", "--quiet", "HEAD", "--", f]).returncode: sys.exit("not committed: " + f)
N = [r["name"] for r in csv.DictReader(open(os.path.join(H, "wcp2_list.csv")))]
if sys.argv[1] == "run":
    for n in N[int(sys.argv[2])::6]: json.dump(dict(name=n, o=one(n, glob.glob(os.path.join(X, "wcp2", "WALLABY_%s_*_cube.fits" % n))[0])), open(os.path.join(H, "pilot_%s.json" % n), "w"))
else:
    T = np.array([q for q in (line(n, json.load(open(os.path.join(H, "pilot_%s.json" % n)))["o"]) for n in N) if q])
    def say(t, k): x = T[k]; print("%-22s %2d | speed: middle %+.3f scatter %.3f root mean square %.3f | before the tilt %+.3f %.3f | off by more than 0.15: %d" % (t, len(x), np.median(x[:, 0]), mad(x[:, 0]), np.sqrt((x[:, 0] ** 2).mean()), np.median(x[:, 1]), mad(x[:, 1]), (abs(x[:, 0]) > .15).sum())); return np.median(x[:, 0]), np.sqrt((x[:, 0] ** 2).mean()), np.median(x[:, 1]), (abs(x[:, 0]) > .15).sum(), len(x)
    a = T[:, 2] >= 45; m, s, b, bad, n = say("our tilt 45 or more", a); print("WORD, tilt 45 or more:", "TOO FEW" if n < 12 else "HOLDS" if abs(m) <= .02 and s <= .07 and abs(b) <= .015 and bad <= 1 else "DOES NOT HOLD")
    if (~a).sum() >= 2: say("our tilt under 45", ~a)
    say("all", a | ~a)
