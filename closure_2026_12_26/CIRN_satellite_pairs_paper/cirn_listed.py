"""CIRN, after the readings, no vote: how much of the forecast's low number for TNG300 was the mistake with the listed speeds, and how much the moment of the simulation?
TNG lists for a central galaxy the mean speed of its whole halo. The forecast used that, at redshift 0 (0.524) and 0.18 (0.532). The mended skies are at redshifts 0.18 and 0.27. Here the listed speeds and the cores' speeds stand side by side at one and the same output, 20 draws of the redshift errors each, with the first reader's own program (CIR1's READER/core_draws.py, its function run, unchanged).
python3 -B cirn_listed.py > cirn_listed.out"""
import os, sys, io, re, json, contextlib
H = os.path.dirname(os.path.abspath(__file__)); C = os.path.join(os.path.dirname(H), "CIR1_do_companions_circle"); P = os.path.join(C, "READER", "core_draws.py"); src = open(P).read(); cut = "for k in keys:"; assert src.count(cut) == 1
sys.argv = ["x", "20", "none", "0"]; g = {"__name__": "x", "__file__": P}; exec(compile(src.split(cut)[0], P, "exec"), g); J = {}
def go(tag, *a):
    f = io.StringIO()
    with contextlib.redirect_stdout(f): g["run"](tag, *a, g["BS"])
    s = f.getvalue(); print(s.split(" | both true")[0]); J[tag] = [float(x) for x in re.search(r"all ([\d.]+) \(draws ([\d.]+)\)", s).groups()]; sys.stdout.flush()
pos, vel, m, Mh, up, _, L, HH, asc = g["g"]["box"]("tng"); go("TNG300 z 0 listed", pos, vel, m, Mh, up, L, HH, asc)
for k in ("z 0.18", "z 0.27"):
    pos, listed, core, m, Mh, up, L, HH, asc, *_ = g["g"]["sky_box"](k)
    for n, v in (("listed", listed), ("cores", core)): go("TNG300 %s %s" % (k, n), pos, v, m, Mh, up, L, HH, asc)
r = json.load(open(os.path.join(C, "cir1_read_B.json")))["new systems"]["0-90"][0]; z = J["TNG300 z 0 listed"][0]; J["parts"] = {}
for k in ("z 0.18", "z 0.27"):
    a, b = J["TNG300 %s listed" % k][0], J["TNG300 %s cores" % k][0]; J["parts"][k] = dict(mistake=b - a, moment=a - z, of_gap_same_moment=(b - a) / (r - a), of_gap_forecast=(b - a) / (r - z), left=r - b)
    print("%s: the mistake is worth %.4f, the moment of the simulation %.4f; of the gap to the real sky (%.4f) the mistake is %.2f at the same moment, %.2f of the gap at redshift 0; left %.4f" % (k, b - a, a - z, r, (b - a) / (r - a), (b - a) / (r - z), r - b))
json.dump(J, open(os.path.join(H, "cirn_listed.json"), "w"), indent=1); print("CIRN; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
