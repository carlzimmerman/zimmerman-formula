"""RGO1 store: every measured disc curve on disk with starlight, old (read by EQP1) and new (never read for this), rings, beams, star discs from images, and the law's full field equation ring by ring.
python3 -W ignore -B rgo1_store.py     prints counts and layout only; no speed is set beside the law here
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math, inspect; sys.dont_write_bytecode = True
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
HERE = os.path.dirname(os.path.abspath(__file__)); up = lambda *a: os.path.join(HERE, "..", *a)
sys.argv = [sys.argv[0]]
for d in (up("..", "closure_2026_12_23", "SWI2_star_discs_from_images"), up("ULM1_law_as_upper_limit"), up("DGT1_disc_geometry_under_the_full_equation")): sys.path.insert(0, d)
import numpy as np, swi2 as S2, ulm1 as U, dgt1 as DG
A, E, P_ = U.A, U.E, U.A.P; LI, num, L10 = E.LI, P_.num, np.log10; REPO = A.B.REPO
OUTF = os.path.join(REPO, "_external_data", "rgo1_rings.npz"); ARC = 1e3 / 206264.8

def apertif_new(L, used):
    """Apertif discs no gas-share lane has used: any tilt from 20 degrees, interacting ones marked"""
    a_ = [a for a in L if a["dec"] > 15]; ra, de, d26 = (np.array([a[k] for a in a_]) for k in ("ra", "dec", "d26")); K, H, G = {}, {}, []
    for q in P_.tsv(os.path.join(P_.FR, "kinem.tsv")): K.setdefault(q["AWES"], []).append((num(q["rad-arcsec"]), num(q["Vcirc"]), num(q["e_Vcirc"])))
    for q in P_.tsv(os.path.join(P_.FR, "density.tsv")): H.setdefault(q["AWES"], []).append((num(q["rad-arcsec"]), max(num(q["SigmaHI"]), 0.)))
    for q in P_.tsv(os.path.join(P_.FR, "galaxies.tsv")):
        n = q["AWES"]; D_ = num(q["Dcf4-1"]); inc = num(q["IncKin"])
        if n in used or not D_ > 0 or not inc >= 20 or int(q["AccepFlag"]) not in (1, 2): continue
        s = np.hypot((ra - num(q["RAJ2000"])) * math.cos(math.radians(num(q["DEJ2000"]))), de - num(q["DEJ2000"])) * 3600
        near = [j for j in np.where(s < np.maximum(20, .25 * d26 * 60))[0] if not (a_[j]["z"] > 0 and abs(a_[j]["z"] * 299792.458 - num(q["Vsyskin"])) > 600)]
        if not near: continue
        a = a_[max(near, key=lambda j: d26[j])]; k = sorted(u for u in K.get(n, []) if u[1] > 0); h = sorted(u for u in H.get(n, []) if u[1] == u[1])
        if not (a["fr"] > 0 and -.3 < a["gr"] < 1.6 and a["a50"] > 0 and len(k) >= 3 and len(h) >= 3) or abs(a["tot"]) > .15: continue
        G.append(dict(E.mk(n, D_, a, *zip(*k), *zip(*h), 1e9 * num(q["MHI"]), "Apertif"), inter=int(q["Inter"])))
    return G

def main():
    M = P_.meta(); L = E.atlas(); ap = {q["AWES"]: q for q in P_.tsv(os.path.join(P_.FR, "galaxies.tsv"))}; old = U.load(); used = {g["n"] for k in "SF" for g in old[k]}
    src = inspect.getsource(E.wallaby).replace("35 <=", "30 <=").replace("<= 80)", "<= 90)"); assert "30 <=" in src and "<= 90)" in src; env = dict(E.__dict__); exec(src, env); wal = [g for g in env["wallaby"](L) if not abs(g["tot"]) > .15]
    tilt = {}
    import csv
    for f in ("AS102.wallaby_pilot_dr1_kinmodel_cat_v01.csv", "AS102.wallaby_pdr2_kinematic_models_v01.csv"): tilt.update({r["name"]: num(r["inc_model"]) for r in csv.DictReader(open(os.path.join(REPO, "_external_data", "wrb1", f)))})
    sp = []                 # SPARC as in GSH1, tilt from 20
    src = inspect.getsource(E.sparc).replace('m["inc"] < 30', 'm["inc"] < 20'); assert '< 20' in src; env = dict(E.__dict__); exec(src, env); sp = env["sparc"]()
    G = [dict(g, new=0) for k in "SF" for g in old[k]] + [dict(g, new=1) for g in sp + apertif_new(L, used) + wal if g["n"] not in used]
    img = {}
    Li = S2.light()
    for w in S2.SM:
        for g in S2.dress(w, Li):
            if w == "fresh" or (S2.WHERE.get((w, g["n"])) is not None and bool(Li["ok"][S2.WHERE[(w, g["n"])]])): img[g["n"]] = (g["r"], g["st"], g["Rd"])
    F = DG.Field(out=50., dr=.03, dz=.006, qr=1.1, qz=1.12, nr=50, nz=5); R = {k: [] for k in ("name id r V eV st gs sti shc sha ms mg Rd Rdi inc ei eD src new inter beam last".split())}; got = 0
    for j, g in enumerate(G):
        n, r = g["n"], g["r"]; s = dict(SPARC=0, Apertif=1, WALLABY=2)[g["src"]]; D_ = M[n]["D"] if s == 0 else g["D"] if "D" in g else num(ap[n]["Dcf4-1"]) if s == 1 else None; assert D_
        inc, ei, eD, beam = (M[n]["inc"], max(M[n]["einc"], 2.), max(M[n]["eD"] / M[n]["D"], .03), 0.) if s == 0 else (num(ap[n]["IncKin"]), 3., .16, num(ap[n]["bmaj"]) * D_ * ARC) if s == 1 else (tilt[n], 3., .16, 30. * D_ * ARC)
        im = img.get(n); ok = im is not None and len(im[0]) == len(r) and np.allclose(im[0], r, rtol=1e-3); got += ok; sh = []
        for f in ("canonical", "alt"):   # full equation over the simple form, stars an exponential disc, hydrogen DGT1's usual profile with this disc's mass
            Lr = r[-1]; u = DG.G / DG.A0[f]; hR, p, sg = DG.hydrogen(max(g["Mg"], 1e6) / 1.33); ss, sG = (DG.cell_mean(F, lambda t, q=q: q(t * Lr)) * u for q in (lambda x: g["Ms"] / (2 * math.pi * g["Rd"] ** 2) * np.exp(-x / g["Rd"]), lambda x: 1.33 * sg(x)))
            y = np.maximum(F.newton(DG.layer(F, ss + sG, .05 / Lr))[4][:, 0], 1e-12); rho = DG.layer(F, ss, g["Rd"] / 8 / Lr) + DG.layer(F, sG, .2 / Lr); q = np.maximum(F.qumond(rho, DG.EPS)[4][:, 0], 1e-12); sh.append(np.interp(r / Lr, F.r, .5 * L10(q / (y * DG.nu(y, 0.)))))
        m = len(r); R["id"].append(np.full(m, j)); [R[k].append(np.asarray(v, float)) for k, v in dict(r=r, V=g["V"], eV=g["eV"], st=g["st"], gs=g["gs"], sti=im[1] if ok else np.full(m, np.nan), shc=sh[0], sha=sh[1]).items()]
        for k, v in dict(name=n, ms=L10(g["Ms"]), mg=L10(g["Mg"]), Rd=g["Rd"], Rdi=im[2] if ok else np.nan, inc=inc, ei=ei, eD=eD, src=s, new=g["new"], inter=g.get("inter", 0), beam=beam, last=r[-1]).items(): R[k].append(v)
    ring = ("id", "r", "V", "eV", "st", "gs", "sti", "shc", "sha"); np.savez(OUTF, **{k: np.concatenate(v) if k in ring else np.array(v) for k, v in R.items()})
    c = {k: np.array(R[k]) for k in ("src", "new", "inc", "inter", "ms", "mg", "Rd", "last", "beam")}; print(len(G), "discs,", sum(len(v) for v in R["r"]), "rings;", got, "with a star disc from an image")
    for w in (0, 1): print(("old", "NEW")[w], {k: int(((c["src"] == s) & (c["new"] == w)).sum()) for s, k in enumerate(("SPARC", "Apertif", "WALLABY"))}, "tilt under 30:", int(((c["new"] == w) & (c["inc"] < 30)).sum()), "interacting:", int(((c["new"] == w) & (c["inter"] > 0)).sum()), "below 10^9:", int(((c["new"] == w) & (10 ** c["ms"] + 10 ** c["mg"] < 1e9)).sum()), "last ring in disc lengths, 16/50/84:", np.round(np.percentile((c["last"] / c["Rd"])[c["new"] == w], (16, 50, 84)), 1))
if __name__ == "__main__": main()
