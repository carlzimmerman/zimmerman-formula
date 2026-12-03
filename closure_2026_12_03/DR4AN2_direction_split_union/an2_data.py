#!/usr/bin/env python3
"""DR4AN2 data side (POST HOC, information only; FROZEN_CRITERIA.md sections 1-4, 8 TW3/TW4).
Gate K0 (the frozen pipeline's own main() with anisotropy_split wrapped, DR4AN1's method), the frame / mutation twins, then the
raw data statistics on the 250 pc sample, the 250-500 pc shell and the union: gamma split, r_b split, cos^2 slope, permutation
scatter, null directions, the 0.3-2 kAU close-pool split.
  python3 -I -B an2_data.py
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory."""
import sys
sys.dont_write_bytecode = True
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import contextlib, copy, csv, io, json, time
import numpy as np
import an2_common as A

H, wbp = A.H, A.wbp
ROOT = A.ROOT
CAT250 = "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv"
SX1U = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_sample_U.csv")
CLOSE_EDGES = [0.3, 0.5, 0.75, 1.0, 1.5, 2.0]
AN1_N5 = {"canonical": dict(g_par=1.1350, s_par=0.0662, g_perp=1.1175, s_perp=0.0625, split=-0.0175, err=0.0911),
          "alt": dict(g_par=1.1350, s_par=0.0687, g_perp=1.1600, s_perp=0.0650, split=0.0250, err=0.0946)}
NPERM = 100
OUT = []


def P(s=""):
    print(s, flush=True); OUT.append(s)


def run_main():
    ctxs = []
    orig = wbp.anisotropy_split

    def wrapped(gN, vt, extra, mod, rng, a0, label):
        ctxs.append(dict(gN=gN.copy(), vt=vt.copy(), extra={k: v.copy() for k, v in extra.items()}, mod=mod,
                         rng_state=copy.deepcopy(rng.bit_generator.state), a0=a0, label=label))
        return orig(gN, vt, extra, mod, rng, a0, label)
    wbp.anisotropy_split = wrapped
    cap = io.StringIO(); argv0 = sys.argv; cwd0 = os.getcwd()
    sys.argv = ["wide_binary_pipeline.py", "--catalog", CAT250]; os.chdir(ROOT)
    code = 0
    try:
        with contextlib.redirect_stdout(cap):
            try:
                wbp.main()
            except SystemExit as e:
                code = e.code
    finally:
        sys.argv = argv0; os.chdir(cwd0); wbp.anisotropy_split = orig
    assert len(ctxs) == 2 and ctxs[0]["label"].endswith("canonical]") and ctxs[1]["label"].endswith("footing]")
    return {"canonical": ctxs[0], "alt": ctxs[1]}, code


def rec_split(ctx, par):
    """split from the generator state recorded at the footing's anisotropy_split call (the pipeline's run_fit, PAR then PERP)."""
    rng = np.random.default_rng(); rng.bit_generator.state = copy.deepcopy(ctx["rng_state"])
    out, sink = {}, io.StringIO()
    for nm, sel in (("par", par), ("perp", ~par)):
        with contextlib.redirect_stdout(sink):
            g, sg, *_ = wbp.run_fit(np.log10(ctx["gN"][sel] / ctx["a0"]), ctx["vt"][sel], ctx["mod"], rng, "AN2")
        out[nm] = (float(g), float(sg))
    (gp, sp), (gq, sq) = out["par"], out["perp"]
    return dict(g_par=gp, s_par=sp, g_perp=gq, s_perp=sq, split=gq - gp, err=float(np.hypot(sp, sq)),
                n_par=int(par.sum()), n_perp=int((~par).sum()))


def gate(ctxs, par):
    ok = int(par.sum()) == 3733
    rows = {}
    for f in A.FOOTS:
        r = rec_split(ctxs[f], par); rows[f] = r
        for k, v in AN1_N5[f].items():
            ok &= f"{r[k]:.4f}" == f"{v:.4f}"
    return bool(ok), rows


def sd(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    return float(np.std(x, ddof=1)) if len(x) > 1 else float("nan")


def close_split(rows_cls, vt, s, par, rng=None, nboot=200):
    """IVW mean over the five close bins of ln median vtilde(PERP) - ln median vtilde(PAR) (vtilde < VTCAP)."""
    vals, errs = [], []
    for lo, hi in zip(CLOSE_EDGES[:-1], CLOSE_EDGES[1:]):
        m = (s >= lo) & (s < hi) & (vt < wbp.VTCAP)
        a, b = vt[m & par], vt[m & ~par]
        d = np.log(np.median(b)) - np.log(np.median(a))
        e = float("nan")
        if rng is not None:
            bs = [np.log(np.median(b[rng.integers(0, len(b), len(b))])) - np.log(np.median(a[rng.integers(0, len(a), len(a))]))
                  for _ in range(nboot)]
            e = float(np.std(bs, ddof=1))
        vals.append(float(d)); errs.append(e)
    return vals, errs


def main():
    t0 = time.time()
    P("DR4AN2 data side -- POST HOC, INFORMATION ONLY. " + A.HDR)
    D = A.load_all()
    P(f"samples: 250 pc {len(D['250']['vt']):,d} pairs; shell {len(D['shell']['vt']):,d} pairs")
    res = {}

    # ---------------- gate K0 and twins TW3 / TW4
    ctxs, code = run_main()
    P(f"[K0] frozen pipeline main() on {CAT250}: exit code {code} ({time.time() - t0:.0f} s)")
    c250 = D["250"]["c"]
    same_in = bool(np.allclose(ctxs["canonical"]["gN"], D["250"]["gN"], rtol=1e-12) and
                   np.allclose(ctxs["canonical"]["vt"], D["250"]["vt"], rtol=1e-12) and
                   np.array_equal(ctxs["canonical"]["extra"]["pa_deg"], c250["pa_deg"]))
    P(f"[K0] this lane's loader gives main()'s gN, vtilde and pa_deg for every pair: {same_in}")
    l, b, pa = c250["l_gal"], c250["b_gal"], c250["pa_deg"]
    par250 = A.classes(pa, A.bearing(l, b, A.T_GC))
    k0, rows = gate(ctxs, par250)
    for f in A.FOOTS:
        r = rows[f]
        P(f"[K0] {f:9s} n_par {r['n_par']}  par {r['g_par']:.4f} +- {r['s_par']:.4f}  perp {r['g_perp']:.4f} +- {r['s_perp']:.4f}  "
          f"split {r['split']:+.4f} +- {r['err']:.4f}   (DR4AN1 N5: {AN1_N5[f]['split']:+.4f} +- {AN1_N5[f]['err']:.4f})")
    K0 = k0 and same_in and code in (0, None)
    P(f"[K0] gate: {'PASS' if K0 else 'FAIL'}")
    par_gal = A.classes(pa, A.bearing(l, b, A.T_GC, pole=np.array([0.0, 0.0, 1.0])))
    tw3, r3 = gate(ctxs, par_gal)
    P(f"[TW3] frame defect re-introduced (bearing from Galactic north): n_par {int(par_gal.sum())}, canonical split "
      f"{r3['canonical']['split']:+.4f}, alt {r3['alt']['split']:+.4f}; gate {'PASS' if tw3 else 'FAIL'} -> twin "
      f"{'PASS (caught)' if not tw3 else 'FAIL (not caught)'}")
    rm = np.random.default_rng(A.SEED_MUT)
    flip = rm.choice(len(pa), size=int(round(0.01 * len(pa))), replace=False)
    par_mut = par250.copy(); par_mut[flip] = ~par_mut[flip]
    tw4, r4 = gate(ctxs, par_mut)
    P(f"[TW4] classes of {len(flip)} pairs flipped: n_par {int(par_mut.sum())}, canonical split {r4['canonical']['split']:+.4f}, "
      f"alt {r4['alt']['split']:+.4f}; gate {'PASS' if tw4 else 'FAIL'} -> twin {'PASS (caught)' if not tw4 else 'FAIL (not caught)'}")
    res["K0"] = dict(pass_=bool(K0), rows=rows, loader_identity=same_in)
    res["TW3"] = dict(caught=not tw3, rows=r3, n_par=int(par_gal.sum()))
    res["TW4"] = dict(caught=not tw4, rows=r4, n_flipped=int(len(flip)))
    if not K0:
        P("K0 FAILED: nothing new is reported.")
        json.dump(res, open(os.path.join(A.HERE, "an2_data.json"), "w"), indent=1)
        open(os.path.join(A.HERE, "an2_data.out"), "w").write("\n".join(OUT) + "\n")
        return 1

    # ---------------- geometry per sample
    G = {}
    for s in A.SAMPLES:
        c = D[s]["c"]
        ref = A.bearing(c["l_gal"], c["b_gal"], A.T_GC)
        psi = A.psi_of(c["pa_deg"], ref)
        G[s] = dict(ref=ref, par=psi < np.pi / 4, c2=np.cos(psi) ** 2)
        P(f"[geom] {s:5s}: n_par {int(G[s]['par'].sum())} / n_perp {int((~G[s]['par']).sum())}; median cos^2 psi {np.median(G[s]['c2']):.3f}")
    res["geom"] = {s: dict(n_par=int(G[s]["par"].sum()), n=int(len(G[s]["par"]))) for s in A.SAMPLES}

    def measure(s, par, c2, f, perm_tag=None):
        d = D[s]
        if s == "250":
            sp = rec_split(ctxs[f], par)
        else:
            sp = A.split(d["gN"], d["vt"], par, f, np.random.default_rng(A.SEED_DATA_FIT))
        sl = A.slope(d["gN"], d["vt"], c2, f, np.random.default_rng(A.SEED_DATA_FIT)) if c2 is not None else None
        return sp, sl

    # ---------------- (a) (b) (c) true direction + permutations
    rp = np.random.default_rng(A.SEED_PERM)
    perms = {s: [rp.permutation(len(D[s]["vt"])) for _ in range(NPERM)] for s in A.SAMPLES}
    res["data"] = {}
    for s in A.SAMPLES:
        d = D[s]; c = d["c"]; R = {}
        for f in A.FOOTS:
            sp, sl = measure(s, G[s]["par"], G[s]["c2"], f)
            psp, psl = [], []
            for p_ in perms[s]:
                psi = A.psi_of(c["pa_deg"][p_], G[s]["ref"])
                a, b_ = measure(s, psi < np.pi / 4, np.cos(psi) ** 2, f)
                psp.append(a["split"]); psl.append(b_["slope"])
            R[f] = dict(split=sp, slope=sl, perm_split_mean=float(np.nanmean(psp)), perm_split_sd=sd(psp),
                        perm_slope_mean=float(np.nanmean(psl)), perm_slope_sd=sd(psl))
            P(f"[a] {s:5s} {f:9s} split {sp['split']:+.4f} +- {sp['err']:.4f} (par {sp['g_par']:.4f}, perp {sp['g_perp']:.4f}); "
              f"permutations mean {R[f]['perm_split_mean']:+.4f} sd {R[f]['perm_split_sd']:.4f}")
            P(f"[c] {s:5s} {f:9s} slope d gamma / d cos^2 {sl['slope']:+.4f} +- {sl['err']:.4f} (bins {', '.join(f'{g:.3f}' for g in sl['g'])}); "
              f"permutations mean {R[f]['perm_slope_mean']:+.4f} sd {R[f]['perm_slope_sd']:.4f}")
        rb = A.rb_split(d["sk"], d["vt"], G[s]["par"])
        prb = []
        for p_ in perms[s]:
            psi = A.psi_of(c["pa_deg"][p_], G[s]["ref"])
            prb.append(A.rb_split(d["sk"], d["vt"], psi < np.pi / 4)["split"])
        R["rb"] = dict(rb, perm_mean=float(np.nanmean(prb)), perm_sd=sd(prb))
        P(f"[b] {s:5s} r_b 2-30 kAU: par {rb['rb_par']:+.4f} +- {rb['e_par']:.4f}, perp {rb['rb_perp']:+.4f} +- {rb['e_perp']:.4f}, "
          f"split {rb['split']:+.4f} +- {rb['err']:.4f}; permutations mean {R['rb']['perm_mean']:+.4f} sd {R['rb']['perm_sd']:.4f}")
        res["data"][s] = R

    # ---------------- union (second path)
    gN = np.concatenate([D[s]["gN"] for s in A.SAMPLES]); vt = np.concatenate([D[s]["vt"] for s in A.SAMPLES])
    parU = np.concatenate([G[s]["par"] for s in A.SAMPLES])
    off = len(D["250"]["vt"])
    RU = {}
    for f in A.FOOTS:
        sp = A.split(gN, vt, parU, f, np.random.default_rng(A.SEED_DATA_FIT))
        ps = []
        for k in range(NPERM):
            pp = []
            for s in A.SAMPLES:
                c = D[s]["c"]
                pp.append(A.psi_of(c["pa_deg"][perms[s][k]], G[s]["ref"]) < np.pi / 4)
            ps.append(A.split(gN, vt, np.concatenate(pp), f, np.random.default_rng(A.SEED_DATA_FIT))["split"])
        RU[f] = dict(split=sp, perm_mean=float(np.nanmean(ps)), perm_sd=sd(ps))
        P(f"[union] {f:9s} split {sp['split']:+.4f} +- {sp['err']:.4f} (n_par {sp['n_par']}); permutations mean {RU[f]['perm_mean']:+.4f} "
          f"sd {RU[f]['perm_sd']:.4f}")
    res["union"] = RU

    # ---------------- (d) null directions (raw splits)
    rr = np.random.default_rng(A.SEED_RAND)
    T = rr.standard_normal((20, 3)); T /= np.linalg.norm(T, axis=1)[:, None]
    ang = np.degrees(np.arccos(np.clip(np.abs(T @ A.T_GC), 0, 1)))
    dirs = [("GC", A.T_GC), ("ROT90", A.T_90)] + [(f"R{i:02d}", T[i]) for i in range(20)]
    res["nulls"] = dict(angle_from_gc_axis_deg=ang.tolist(),
                        l=(np.degrees(np.arctan2(T[:, 1], T[:, 0])) % 360).tolist(), b=np.degrees(np.arcsin(T[:, 2])).tolist(), rows={})
    for s in A.SAMPLES + ("union",):
        res["nulls"]["rows"][s] = {}
        for f in A.FOOTS:
            row = {}
            for nm, t in dirs:
                if s == "union":
                    pp = np.concatenate([A.classes(D[x]["c"]["pa_deg"], A.bearing(D[x]["c"]["l_gal"], D[x]["c"]["b_gal"], t)) for x in A.SAMPLES])
                    r = A.split(gN, vt, pp, f, np.random.default_rng(A.SEED_DATA_FIT))
                else:
                    c = D[s]["c"]; pp = A.classes(c["pa_deg"], A.bearing(c["l_gal"], c["b_gal"], t))
                    r = rec_split(ctxs[f], pp) if s == "250" else A.split(D[s]["gN"], D[s]["vt"], pp, f, np.random.default_rng(A.SEED_DATA_FIT))
                row[nm] = dict(split=r["split"], err=r["err"], n_par=r["n_par"])
            gc = abs(row["GC"]["split"])
            nbig = sum(abs(row[f"R{i:02d}"]["split"]) >= gc for i in range(20))
            res["nulls"]["rows"][s][f] = dict(row=row, n_random_at_or_above_gc=int(nbig))
            P(f"[d] {s:5s} {f:9s} GC {row['GC']['split']:+.4f}; ROT90 {row['ROT90']['split']:+.4f} +- {row['ROT90']['err']:.4f}; "
              f"random |split| >= |GC| in {nbig}/20; random splits 5/50/95 % "
              + "/".join(f"{np.percentile([row[f'R{i:02d}']['split'] for i in range(20)], q):+.4f}" for q in (5, 50, 95)))

    # ---------------- (b) close pool 0.3-2 kAU (250 pc only)
    rows_ = list(csv.DictReader(open(SX1U)))
    col = lambda k: np.array([float(r[k]) for r in rows_])
    sU, vU, MtU, dU = col("sep_kAU"), col("v_perp_kms"), col("M1_msun") + col("M2_msun"), col("d_pc")
    assert dU.max() < 250.0
    vtU = vU * 1e3 / np.sqrt(H.G * MtU * H.MSUN / (sU * H.KAU))
    keep = (sU >= 0.3) & (sU < 2.0)
    lU, bU, paU = col("l_gal")[keep], col("b_gal")[keep], col("pa_deg")[keep]
    sU, vtU = sU[keep], vtU[keep]
    refU = A.bearing(lU, bU, A.T_GC); parC = A.classes(paU, refU)
    vals, errs = close_split(None, vtU, sU, parC, rng=np.random.default_rng(A.SEED_PERM + 1))
    w = 1 / np.asarray(errs) ** 2; stat = float(np.sum(w * vals) / np.sum(w)); estat = float(1 / np.sqrt(np.sum(w)))
    rpc = np.random.default_rng(A.SEED_PERM + 2); pst = []
    for _ in range(NPERM):
        pc = A.classes(paU[rpc.permutation(len(paU))], refU)
        v_, _e = close_split(None, vtU, sU, pc)
        pst.append(float(np.sum(w * np.asarray(v_)) / np.sum(w)))
    res["close"] = dict(n=int(keep.sum()), n_par=int(parC.sum()), bins=vals, bin_err=errs, stat=stat, err_boot=estat,
                        perm_mean=float(np.mean(pst)), perm_sd=sd(pst))
    P(f"[b] 250 close pool 0.3-2 kAU ({int(keep.sum()):,d} pairs, n_par {int(parC.sum())}): ln-median split per bin "
      + ", ".join(f"{v:+.4f}" for v in vals) + f"; IVW {stat:+.4f} +- {estat:.4f}; permutations mean {np.mean(pst):+.4f} sd {sd(pst):.4f}")
    P("[b] shell close pool 0.3-2 kAU: NOT AVAILABLE (no close pool was built for the shell)")

    res["wall_s"] = time.time() - t0
    P(f"wall {res['wall_s']:.0f} s. " + A.HDR)
    json.dump(res, open(os.path.join(A.HERE, "an2_data.json"), "w"), indent=1, default=float)
    open(os.path.join(A.HERE, "an2_data.out"), "w").write("\n".join(OUT) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
