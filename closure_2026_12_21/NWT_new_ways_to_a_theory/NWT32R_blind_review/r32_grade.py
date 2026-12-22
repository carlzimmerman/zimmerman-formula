#!/usr/bin/env python3
"""NWT32R step 3: G11a's stored grader (KRR1 through ISO1, text unedited; only the PATH of the lens file is replaced) with lenses cut
in the published mass. The harness cuts on the file's logM and pulls with the file's Mgal x 10^0.095 (and x 10^0.15 more for early types in its
CENTRAL corner), so the file holds logM = published mass and Mgal = wanted M_gal / 10^0.095. Neighbour counts: ISO1's, as stored
(row nb32: NWT32's). Rows noE set the early-type addition to zero; the law alone swaps the lens mass function. For speed the harness is built once,
its own lens-reading lines are run again per row, and repeated projections are remembered; a plain run of the stored row gives the same chi2 to every digit.
  nice -n 10 python3 -B r32_grade.py B|law [ROW ...]   -> cache/g_ROW_*.json    (rows: see ROWS)
  python3 -B r32_grade.py table                        -> r32_grade.out / r32_grade.json
Needs cache/lists.npz from r32_blind.py. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import contextlib, io, json, math, os, sys, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..")); C = os.path.join(HERE, "cache")
DATA = os.path.join(REPO, "real_research", "data", "lensing_rar"); ISOD = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection")
ISO = os.path.join(ISOD, "iso1_g11a.py"); NBF = os.path.join(ISOD, "iso1_nb_iso.npz"); FOOTS = ("canonical", "alt"); LINE = 73.68
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; Gm = 6.6743e-11 * 1.98847e30 / 3.0857e22 ** 2; T0 = time.time(); EDG = np.array([8.5, 10.3, 10.6, 10.8, 11.0])
fgas = lambda lm: np.log10(1 + 10 ** (-0.69 * lm + 6.63))
SH = [-0.2, -0.1, 0.0, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4]
nm_ = lambda s: f"{s:+.2f}" if round(s * 100) % 10 else f"{s:+.1f}"
# row: (list, pull shift in dex, early-type addition of the CENTRAL corner kept?, what it is)
ROWS = {"stored": ("gate", 0, 1, "the gate as stored: cut MED + 0.15, pull + 0.095, early types + 0.15"),
        "cutonly": ("gatecut", 0, 1, "the gate's own lenses, only the cut moved by + 0.095"),
        "weighted": ("pubw", 0, 1, "published cut and mass, lenses drawn by their lensing weight"),
        "gas32": ("pubgas", 0, 1, "as pub+0.0, but gas worked out on the mass lowered by 0.095 (NWT32's lens file), neighbours as stored"),
        "nb32": ("pubgas", 0, 1, "as gas32, with NWT32's recounted neighbours: NWT32's own setting"),
        "gama": ("pubg", 0, 1, "published cut, pull shifted per bin to GAMA DR4 (+0.096 +0.028 0.000 -0.022)")}
for s in SH:
    ROWS[f"pub{nm_(s)}"] = ("pub", s, 1, f"published cut and mass, pull {nm_(s)} dex"); ROWS[f"noE{nm_(s)}"] = ("pub", s, 0, f"the same without the early-type + 0.15, pull {nm_(s)} dex")


def lensfile(kind, shift):
    """returns the path of a lens file in the harness's own format"""
    if kind == "gate":
        return os.path.join(DATA, "lr_lenses.npz")
    if kind == "gatecut":
        d = np.load(os.path.join(DATA, "lr_lenses.npz")); lm, mg, ty, z = d["logM"] + 0.095, d["Mgal"], d["typ"], d["z"]
    else:
        d = np.load(os.path.join(C, "lists.npz")); lm, ty, z = d["lm"], d["typ"], d["z"]; mg = 10 ** (lm + fgas(lm) - 0.095)
        if kind == "pubw":
            K = np.load(os.path.join(DATA, "ksy1_perlens_R.npz")); L = np.load(os.path.join(DATA, "lr_lenses.npz")); e = K["R_edges"]; ir = [i for i in range(15) if e[i] > 0.2 and e[i + 1] < 1.2]
            w = K["WW"][:, ir].sum(1); ze = np.arange(0.1, 0.501, 0.02); iz = np.digitize(L["z"], ze) - 1; W = np.interp(z, 0.5 * (ze[1:] + ze[:-1]), [w[iz == i].mean() for i in range(20)])
            i = np.random.default_rng(20261222).choice(len(z), 1000000, p=W / W.sum()); lm, mg, ty, z = lm[i], mg[i], ty[i], z[i]
        if kind == "pubgas":
            mg = 10 ** (lm - 0.095 + fgas(lm - 0.095))
        if kind == "pubg":
            mg = mg * 10 ** np.array([0.096, 0.028, 0.0, -0.022])[np.clip(np.digitize(lm, EDG) - 1, 0, 3)]
    p = os.path.join(C, f"lens_{kind}{shift:+.2f}.npz"); np.savez(p, logM=lm, Mgal=mg * 10 ** shift, typ=ty, z=z); return p


_I = {}


def harness(path):
    if not _I:
        src = open(ISO).read(); av = sys.argv; sys.argv = [ISO, "main"]; _I.update({"__file__": ISO, "__name__": "iso1_lib"})
        with contextlib.redirect_stdout(io.StringIO()):
            exec(compile(src[:src.index("# ---------------- reproduction with the old inputs (main mode only)")], ISO, "exec"), _I)
        sys.argv = av
    a = 'os.path.join(DATA, "lr_lenses.npz")'; assert _I["SRC_P"].count(a) == 1; sp = _I["SRC_P"]; _I["SRC_P"] = sp.replace(a, repr(path)); NS = _I["build"](NBF, None); _I["SRC_P"] = sp; assert NS["KA_OK"]; return NS


def remember(NS):
    """speed only: the harness projects the same mass profiles again and again; keep each result, keyed by the profile itself"""
    f0, memo, probe = NS["cyl_from_M3"], {}, np.geomspace(1e-6, 100, 41)

    def g(M3fun, grid=None):
        k = (np.asarray(M3fun(probe), float).tobytes(), 0 if grid is None else len(grid))
        if k not in memo:
            memo[k] = f0(M3fun, grid)
        return memo[k]
    NS["cyl_from_M3"] = g


def relens(NS, path):
    """runs the harness's own lines that read the lens file and bin it, on another file"""
    s = _I["SRC_P"]; t = s[s.index("LN = np.load("):s.index("# neighbour projection tensor")].replace('os.path.join(DATA, "lr_lenses.npz")', repr(path))
    with contextlib.redirect_stdout(io.StringIO()):
        exec(compile(t, "krr1_lens_lines", "exec"), NS)


def law(f, Mb, z, k=3, sup="R6cX", mult=1.0, t1=False):
    """the law alone: M(r) = M/2 + sqrt(M^2/4 + M a0 r^2 / G), no cold dark energy lump"""
    return lambda r: 0.5 * Mb + np.sqrt(0.25 * Mb ** 2 + Mb * A0[f] * np.asarray(r, float) ** 2 / Gm)


def run_all(arm, rows):
    NS = harness(lensfile("gate", 0)); remember(NS); fimf = dict(NS["FIMF"])
    if arm == "law alone":
        NS["M3_formB"] = law
    for row in rows:
        kind, sh, early, what = ROWS[row]; p = lensfile(kind, sh); o = dict(row=row, what=what, grades={})
        if sh:   # pull only: keep the neighbour counts that belong to the unshifted list
            relens(NS, lensfile(kind, 0.0)); keep = NS["NCNT"]; relens(NS, p); NS["NCNT"] = keep
        else:
            NS["ISO_NB"] = os.path.join(HERE, "..", "NWT32_random_points", "cache", "nb_V8.npz") if row == "nb32" else NBF; relens(NS, p)
        NS["_cache"].clear(); NS["FIMF"].update(fimf if early else dict(central=0.0, top=0.0))
        d = np.load(p); lm = d["logM"]; pull = np.log10(d["Mgal"]) + 0.095 + (0.15 * early) * d["typ"]
        o["bins"] = [dict(N=b["N"], z=b["z"], fe=b["fe"]) for b in NS["BINS"]]; o["pull"] = [float(np.log10(np.mean(10 ** pull[(lm >= a) & (lm < c)]))) for a, c in zip(EDG[:-1], EDG[1:])]
        for f in FOOTS:
            outs, _ = NS["corner_set"]("B", f, 3, "R6cX"); r = {}
            for cn in ("CENTRAL", "FAVOURABLE", "UNCORRECTED"):
                g = NS["grade"](outs[cn]); r[cn] = dict(chi2=g["chi2"], pass_=g["pass_"], groups={k: (g[k]["logA"], g[k]["nsig"]) for k in NS["GROUPS"]})
            r["fav"] = {k: (v if isinstance(v, str) else float(v)) for k, v in outs["_fav_choice"].items()}; o["grades"][f"{arm}|{f}"] = r
        json.dump(o, open(os.path.join(C, f"g_{row}_{arm[:3]}.json"), "w"), indent=1)
        print(f"{arm} {row:9s} [{time.time() - T0:.0f} s] pull " + " ".join(f"{x:.2f}" for x in o["pull"]) + " | " + "; ".join(f"{k} {v['CENTRAL']['chi2']:.4f} (fav {v['FAVOURABLE']['chi2']:.1f})" for k, v in o["grades"].items()), flush=True)


def table():
    OUT = []

    def P(s=""):
        print(s); OUT.append(s)
    arms = ("form B", "law alone"); G = {}
    for r in ROWS:
        a_, b_ = (json.load(open(os.path.join(C, f"g_{r}_{x[:3]}.json"))) for x in arms); a_["grades"].update(b_["grades"]); G[r] = a_
    P("NWT32R step 3. G11a's stored grader, published profile, 48 points, line 73.68. Changed: the lens file; in rows noE also the early-type addition (zero); in row nb32 also the neighbour counts. CENTRAL corner; FAVOURABLE in brackets.")
    s = G["stored"]["grades"]; ok = all(abs(s[k]["CENTRAL"]["chi2"] - v) < 0.02 for k, v in (("form B|canonical", 199.1118), ("form B|alt", 195.8267), ("law alone|canonical", 127.03), ("law alone|alt", 95.08)))
    P(f"control, the stored lens file returns 199.1118 / 195.8267 and 127.03 / 95.08: {'PASS' if ok else 'FAIL'}\n")
    P(f"{'row':10s} {'form B canonical':>18s} {'form B alt':>18s} {'law canonical':>18s} {'law alt':>18s} | log<M_gal> of the pull per bin | what")
    for r, g in G.items():
        P(f"{r:10s} " + " ".join(f"{g['grades'][f'{a}|{f}']['CENTRAL']['chi2']:9.1f} ({g['grades'][f'{a}|{f}']['FAVOURABLE']['chi2']:6.1f})" for a in arms for f in FOOTS) + " | " + " ".join(f"{x:.2f}" for x in g["pull"]) + " | " + g["what"])
    P("\nlog10(data / model) (sigma) per radius group, CENTRAL: 0.1, 0.2, 0.35, 0.5 to 1.1, 1.3 to 2.7 Mpc; harness's pass needs all within 2 sigma and p >= 0.01")
    for r in ("stored", "pub+0.0", "noE+0.0", "pub-0.1", "pub+0.1", "noE+0.1", "pub+0.15", "pub+0.2", "noE+0.2", "noE+0.25", "noE+0.3"):
        for a in arms:
            for f in FOOTS:
                g = G[r]["grades"][f"{a}|{f}"]["CENTRAL"]; P(f"  {r:8s} {a:9s} {f:9s} " + " ".join(f"{(v[0] if v[0] is not None else float('nan')):+.3f}({v[1]:+.1f})" for v in g["groups"].values()) + f"  chi2 {g['chi2']:.1f} {'PASS' if g['pass_'] else 'fail'}")
    P("\nany row, any corner, that passes the harness's own test: " + (", ".join(f"{r}/{k}/{c}" for r, g in G.items() for k, v in g["grades"].items() for c in ("CENTRAL", "FAVOURABLE") if v[c]["pass_"]) or "none"))
    P("rows and corners with chi2 under the line 73.68: " + (", ".join(f"{r}/{k}/{c} {v[c]['chi2']:.1f}" for r, g in G.items() for k, v in g["grades"].items() for c in ("CENTRAL", "FAVOURABLE") if v[c]["chi2"] <= LINE) or "none"))
    P("\npull shift that chi2 likes best, and where it crosses 73.68 (CENTRAL, straight lines between the steps shown)")
    for fam, nm in (("pub", "with the early-type + 0.15"), ("noE", "without it")):
        for a in arms:
            for f in FOOTS:
                c = np.array([G[f"{fam}{nm_(x)}"]["grades"][f"{a}|{f}"]["CENTRAL"]["chi2"] for x in SH]); i = int(np.argmin(c)); xs = np.linspace(SH[0], SH[-1], 601); y = np.interp(xs, SH, c); u = xs[y <= LINE]
                P(f"  {nm:27s} {a:9s} {f:9s} chi2 at " + " ".join(f"{nm_(x)}:{v:.0f}" for x, v in zip(SH, c)) + f" | least {c[i]:.1f} at {nm_(SH[i])}" + (f"; under the line from {u[0]:+.2f} to {u[-1]:+.2f}" if len(u) else "; never under the line"))
    P("\nInformation only; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
    json.dump(G, open(os.path.join(HERE, "r32_grade.json"), "w"), indent=1); open(os.path.join(HERE, "r32_grade.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0 if ok else 1)


if __name__ == "__main__":
    if sys.argv[1] == "table":
        table()
    run_all({"B": "form B", "law": "law alone"}[sys.argv[1]], sys.argv[2:] or list(ROWS))
