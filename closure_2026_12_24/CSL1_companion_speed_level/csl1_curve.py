"""CSL1 (a): the read-through, true level to read level, on three simulated skies with fair changes of choices. Made-up skies only; the real companions' speeds are not used (their places and numbers are, as weights).
python3 -W ignore -B csl1_curve.py Simba | TNG100 | TNG300 | EAGLE -> csl1_curve_*.json/.out. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from csl1_lib import *; LG = []
def P(s=""): print(s, flush=True); LG.append(s)
T = np.load(os.path.join(STORE, "target.npy")); F = np.array([.3, .4, .5, .6, .7, .8, .9, 1., 1.1, 1.2, 1.35, 1.5, 1.8]); SK = dict(Simba=((0, 1, 2), 1), TNG100=((0, 1, 2), 1), TNG300=((0,), .6), EAGLE=((0, 1, 2), 1)); out = {}; row = lambda v: "  ".join("%.2f" % x for x in 10 ** np.asarray(v))
def light(V): c = np.polyfit(V["mb"], V["m200"], 3); return (V["m200"] < np.polyval(c, V["mb"]))[V["i"]] | ~V["cen"][V["i"]]
def cut(V, k): W = dict(V); [W.__setitem__(q, V[q][k]) for q in ("i", "j", "R", "dv", "r3", "s0", "same")]; return W
def curve(V, noise=25., **kw): return np.array([readlevel(V, planted(V, V["law"], f, **kw)[0], T, noise=noise) for f in F])
if __name__ == "__main__":
    for n, (ax, th) in [(q, SK[q]) for q in sys.argv[1:2]]:
        z = sim(n); V = view(z, ax, thin=th); w = abs(V["dv"]) < 1000; st = step_of(V["mb"][V["i"]]); P("%s: companions in the window by step %s; host is a central %.2f; in the host's own halo %.2f %.2f %.2f %.2f; within 600 kpc %.2f" % (n, np.bincount(st[w]), V["cen"][V["i"]][w].mean(), *[V["same"][w & (st == q)].mean() for q in range(4)], (V["r3"] < 600)[w].mean()))
        rows = {"halo": curve(V), "within 600 kpc": curve(V, bound="near"), "within R200": curve(V, bound="r200"), "ratio of pulls at one place": curve(V, jeansy=False), "strangers share half": curve(V, rest=.5), "hosts really centrals": curve(cut(V, V["cen"][V["i"]])), "lighter half of halos": curve(cut(V, light(V))), "no error in speeds": curve(V, noise=1.)}
        for lim in (9.2, 9.6): rows["companions above 10^%.1f" % lim] = curve(cut(V, z["ms"][V["j"]] > lim))
        rows["inside 190 kpc"] = curve(cut(V, V["R"] < 190)); rows["lone out to 1 Mpc"] = curve(view(z, ax, thin=th, iso=1000.)); e = readlevel(V, planted(V, V["law"])[0], T, boot=30)[1]; P("  error of the box itself at f = 1 (dex): " + "  ".join("%.3f" % q for q in e)); out[n] = dict(rows={k: v.tolist() for k, v in rows.items()}, e=e.tolist())
        for k, v in rows.items(): P("  %-30s law x 0.7 reads %s | x 1 reads %s | x 1.35 reads %s" % (k, row(v[4]), row(v[7]), row(v[10])))
        for m in ("moster", "lensing", "calm2", "calm7", None):
            V2 = None if m is None else v2(m[:4] if "calm" in m else m, V["ms"], V["mg"], **(dict(eta=float(m[4:]), am=.7) if "calm" in m else {})); b = V["same"] & V["cen"][V["i"]] & w; t = .5 * L10(at(jeans(V["real"] if m is None else V2), V["i"], np.minimum(V["r3"], 900)) / at(jeans(V["law"]), V["i"], np.minimum(V["r3"], 900))); tr = [np.median(t[b & (st == q)]) for q in range(4)]; r = readlevel(V, planted(V, V2)[0], T); back = [np.interp(r[q], rows["halo"][:, q], L10(F)) for q in range(4)]
            P("  planted %-8s true %s | read %s | true again from this box's own curve %s" % (m or "its own", row(tr), row(r), row(back))); out[n]["plant_%s" % m] = [list(map(float, tr)), r.tolist(), list(map(float, back))]
    json.dump(dict(F=F.tolist(), sims=out), open(os.path.join(ME, "csl1_curve_%s.json" % n), "w")); P(END2); open(os.path.join(ME, "csl1_curve_%s.out" % n), "w").write("\n".join(LG) + "\n")
