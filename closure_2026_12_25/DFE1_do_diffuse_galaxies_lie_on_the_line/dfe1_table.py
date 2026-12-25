"""DFE1 table: ALFALFA galaxies of the diffuse ones' mass and gas share, the diffuse ones among them, all treated alike.
python3 -W ignore -B dfe1_table.py     writes _external_data/dfe1/table.npz and dfe1_table.out. No width is set beside any forecast here.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, csv, json, contextlib, io; sys.dont_write_bytecode = True; csv.field_size_limit(10 ** 9)
for k_ in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(k_, "1")
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); W = os.path.join(REPO, "_external_data", "dfe1"); DAT = os.path.join(REPO, "real_research", "data"); SGA = os.path.join(REPO, "_external_data", "dtf1_desi_tf", "sga.csv")
import numpy as np
from scipy.spatial import cKDTree
END = "DFE1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."
L10 = np.log10; fl = lambda x: float(x) if x not in ("", None, "nan") else np.nan
def tab(p):
    h, o = None, []
    for l in open(os.path.join(DAT, p)):
        if l.startswith("#") or not l.strip(): continue
        q = [x.strip() for x in l.rstrip("\n").split("\t")]
        if h is None: h = q
        elif q[0] and q[0][0] != "-": o.append(dict(zip(h, q)))
    return o
xyz = lambda ra, dec: np.stack([np.cos(np.radians(dec)) * np.cos(np.radians(ra)), np.cos(np.radians(dec)) * np.sin(np.radians(ra)), np.sin(np.radians(dec))], 1)
mue = lambda mr, a50, E: mr - 2.165 * E + 2.5 * L10(2 * np.pi * a50 ** 2)            # mean light per area inside the half-light ellipse, laid flat (long axis only: no tilt enters)
def main():
    out = []; say = lambda s: (print(s, flush=True), out.append(s)); os.makedirs(W, exist_ok=True)
    a = {r["AGC"]: r for r in tab("alfalfa_a100_haynes2018.tsv") if r["HI"] == "1"}; d = {r["AGC"]: r for r in tab("alfalfa_sdss_durbala2020_t1.tsv")}; e = {r["AGC"]: r for r in tab("alfalfa_sdss_durbala2020_t2.tsv")}; k = [x for x in a if x in d and x in e]; c = lambda T, n: np.array([fl(T[x][n]) for x in k])
    ms, mm = c(e, "logMsT"), c(e, "logMsM"); ms = np.where(np.isfinite(ms), ms, mm); t = dict(agc=np.array([int(x) for x in k]), ms=ms, mg=c(a, "logMHI") + L10(1.33), W=c(a, "W50"), eW=c(a, "e_W50"), W20=c(a, "W20"), snr=c(a, "SNR"), D=c(a, "Dist"), cz=c(a, "Vhel"), ba=c(d, "b/a"), eba=c(d, "e_b/a"), flag=c(d, "Flag"), ra=c(d, "RAJ2000"), dec=c(d, "DEJ2000")); t["mb"] = L10(10 ** t["ms"] + 10 ** t["mg"]); t["s"] = t["mg"] - t["ms"]; n = len(k)
    HU = {r["AGC"]: r for r in tab("alfalfa_huds_leisman2017.tsv")}; t["hud"] = np.array([x in HU for x in k]); say(f"{n} ALFALFA sources with SDSS shapes and star masses; {t['hud'].sum()} of Leisman et al.'s {len(HU)} diffuse galaxies among them")
    sys.path.insert(0, os.path.join(REPO, "closure_2026_12_24", "HBM2_zhou_arecibo_lines_refit"))
    with contextlib.redirect_stdout(io.StringIO()): import hbm2; L = hbm2.L; A, B, C = L.sample_A(), L.sample_B(), hbm2.rows_C()
    ME = {v["name"].split()[-1]: v for v in json.load(open(os.path.join(L.R10, "raw10_meas.json"))).values() if v["kind"] == "hud"}; Z = np.array([sm(r["name"]) for r in B])
    S = [(fl(x["ra"]), fl(x["dec"]), fl(x["r_sma50"]), fl(x["ba"]), fl(x["r_mag_sb26"]), fl(x["ebv"]), fl(x["z_leda"])) for x in csv.DictReader(open(SGA))]; S = np.array(S); T = cKDTree(xyz(S[:, 0], S[:, 1])); p = xyz(t["ra"], t["dec"]); dd, ii = T.query(p); m = (dd * 206265 < 12) & (S[ii, 2] > 0) & np.isfinite(S[ii, 4]); g = lambda j: np.where(m, S[ii, j], np.nan)
    t["a50"], t["ba2"], t["mue"] = g(2), g(3), mue(g(4), g(2), g(5)); own = np.zeros(n, bool)
    for j in np.flatnonzero(t["hud"]):
        v = ME.get(k[j]); t["a50"][j] = t["ba2"][j] = t["mue"][j] = np.nan
        if v and v["img"].get("ok") and np.isfinite(v["ebv"]): i = v["img"]; t["a50"][j] = i["ah_px"] * i["pix"]; t["ba2"][j] = i["q"]; t["mue"][j] = mue(22.5 - 2.5 * np.log10(i["fr"]), t["a50"][j], v["ebv"]); own[j] = True
    t["rh"] = t["a50"] * t["D"] * 1e3 / 206265; both = np.flatnonzero(t["hud"] & m & own); say("the three listed ones that the atlas also has, light per area own image minus atlas: " + " ".join(f"{t['mue'][j] - mue(S[ii[j], 4], S[ii[j], 2], S[ii[j], 5]):+.2f}" for j in both))
    dz, _ = cKDTree(xyz(Z[:, 0], Z[:, 1])).query(p); t["zhou"] = dz * 206265 < 60; ca = {r["agc"]: r for r in C}; t["zhouA"] = np.isin(t["agc"], list(ca)) & ~t["hud"]
    for j in np.flatnonzero(t["zhouA"]): v = ca[int(k[j])]; t["rh"][j] = v["rh"] / v["D"] * t["D"][j]; t["ba2"][j] = v["q"]; t["mue"][j] = np.nan
    say(f"Zhou et al.'s: {t['zhou'].sum()} within 1 arcmin of a source here, {t['zhouA'].sum()} of the 44 with a raw line and not on the first list; in the box {(t["zhouA"] & (t["mb"] > 8.7) & (t["mb"] < 9.6) & (t["D"] > 25) & (t["snr"] >= 6.5)).sum()}")
    # company: another ALFALFA source, or an atlas galaxy with a redshift, within 350 kpc and 500 km/s (Leisman et al.'s rule for being alone)
    PA = np.concatenate([p, xyz(S[:, 0], S[:, 1])]); VA = np.concatenate([t["cz"], S[:, 6] * 299792.458]); ok = np.isfinite(PA).all(1) & np.isfinite(VA); PA, VA = PA[ok], VA[ok]; K = cKDTree(PA); com = np.zeros(n, int); r = .35 / np.maximum(t["D"], 5)
    for lo in range(0, n, 4000):
        for j, q in enumerate(K.query_ball_point(np.nan_to_num(p[lo:lo + 4000]), r[lo:lo + 4000]), lo): q = np.array(q, int); com[j] = int(((abs(VA[q] - t["cz"][j]) < 500) & (np.linalg.norm(PA[q] - p[j], axis=1) * 206265 > 20)).sum()) if len(q) else 0
    t["com"] = com; np.savez(os.path.join(W, "table.npz"), **t)
    base = (t["mb"] > 8.7) & (t["mb"] < 9.6) & (t["D"] > 25) & (t["D"] < 130) & np.isfinite(t["ba"]) & np.isfinite(t["s"]) & (t["snr"] >= 6.5); u = base & t["hud"]; o = base & ~t["hud"] & ~t["zhou"]; al = com == 0; q = lambda x: " ".join(f"{v:.2f}" for v in np.nanpercentile(x, [5, 16, 50, 84, 95]))
    say(f"in the box (ordinary mass 10^8.7 to 10^9.6, 25 to 130 Mpc, signal to noise 6.5 up): listed diffuse {u.sum()} ({(u & al).sum()} alone, {(u & np.isfinite(t['mue'])).sum()} with an image), others {o.sum()} ({(o & al).sum()} alone, of them {(o & al & np.isfinite(t['mue'])).sum()} in the atlas)")
    for lab, z in (("listed diffuse", u), ("others, alone", o & al), ("others, alone, as diffuse (24.3 up, 1.5 kpc up)", o & al & (t["mue"] > 24.3) & (t["rh"] > 1.5)), ("the same with company", o & ~al & (t["mue"] > 24.3) & (t["rh"] > 1.5))): say(f"  {lab}: n {z.sum()}"); [say(f"     {b:28s} {q(t[c_][z])}") for c_, b in (("mb", "log ordinary mass"), ("s", "log gas over stars"), ("mue", "r mag per arcsec2, laid flat"), ("rh", "half-light radius, kpc"), ("ba", "axis ratio, SDSS"), ("ba2", "axis ratio, atlas or image"), ("snr", "signal to noise"), ("D", "distance, Mpc"))]
    say(END); open(os.path.join(HERE, "dfe1_table.out"), "w").write("\n".join(out) + "\n")
def sm(n):
    """SMDGhhmmsss+ddmmss to degrees"""
    q = n[4:]; i = max(q.find("+"), q.find("-")); r, d = q[:i], q[i + 1:]; g = -1 if q[i] == "-" else 1; return (int(r[:2]) + int(r[2:4]) / 60 + float(r[4:6] + "." + r[6:]) / 3600) * 15, g * (int(d[:2]) + int(d[2:4]) / 60 + int(d[4:6]) / 3600)
if __name__ == "__main__": main()
