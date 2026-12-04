#!/usr/bin/env python3
"""DR4RC1 control catalogue (criteria FROZEN_CRITERIA.md section 2, committed alone first as f51b816ef2).

For each sample (U: the live extract within 250 pc, read-only; V: the 250-500 pc shell) this script
  * applies the lane's pre-cuts to the candidate pairs (stage F) and sums R over them per separation bin;
  * applies the same pre-cuts to the 30 shifted realisations (stage E, shifted theta) and counts them per bin;
  * forms the calibration factor kappa = (shifted count / 30) / (sum R over pre-cut candidates), per bin and per pool;
  * keeps the vtilde of shifted pairs that also pass RUWE < 1.4 and ipd_frac_multi_peak <= 2 (the control velocity set);
  * checks KC1-KC3.
No network. Reads only; writes rc1_control.npz / .json / .out in this folder.
POST HOC, information only. kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
  caffeinate -i nice -n 17 python3 -I -B rc1_control.py
"""
import sys
sys.dont_write_bytecode = True
import csv, json, math, os, socket, time
import numpy as np


def _no_net(*a, **k):
    raise RuntimeError("network access forbidden (DR4RC1)")


socket.socket.connect = socket.socket.connect_ex = socket.create_connection = socket.getaddrinfo = _no_net
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "prep_2026/gaia_dr4_prep"))
import wide_binary_pipeline as wbp  # noqa: E402  (read-only: mass_of_MG, G, MSUN, AU)
sys.path.pop(0)

WB = os.path.join(ROOT, "real_research/data/widebinaries")
CFG = {
    "U": dict(ext=os.path.join(WB, "dr4_extract"), stageF=os.path.join(WB, "dr4_extract/stage_F.npz"),
              stageE=os.path.join(WB, "dr4_extract/stage_E.npz"), lo=0.0, hi=250.0,
              cat=os.path.join(WB, "dr4_extract_bulk/sx1/sx1_sample_U.csv")),
    "V": dict(ext=os.path.join(WB, "dr4cs1_shell/side/real_research/data/widebinaries/dr4_extract"),
              stageF=os.path.join(WB, "dr4cs1_shell/stage_F/stage_F.npz"), stageE=os.path.join(WB, "dr4cs1_shell/stage_E"),
              lo=250.0, hi=500.0, cat=os.path.join(ROOT, "_external_data/dr4zx1_inputs/asx1_sample_V_copy.csv"),
              ux2R=os.path.join(ROOT, "closure_2026_12_03/DR4UX2_far_pool_30_100_kau/work/ux2_R_all.npz")),
}
EDGES = np.array([0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0])
NB, NCL, NSHIFT = 12, 5, 30
COLS = ("source_id", "parallax", "parallax_error", "pmra", "pmdec", "phot_g_mean_mag", "ruwe", "ipd_frac_multi_peak", "b")
REL = lambda p: os.path.relpath(p, ROOT)
lines = []


def P(s=""):
    print(s, flush=True); lines.append(s)


def precut(S, a, b, th, lo, hi):
    """the lane's pre-cuts (criteria section 2) with theta passed in; returns mask, s_kAU, M_tot, vtilde, vtilde_orbmax."""
    p1, p2 = S["parallax"][a].astype(float), S["parallax"][b].astype(float)
    e1, e2 = S["parallax_error"][a].astype(float), S["parallax_error"][b].astype(float)
    with np.errstate(divide="ignore", invalid="ignore"):
        d1, d2 = 1000 / p1, 1000 / p2
        dist = 0.5 * (d1 + d2)
        sd = np.hypot(1000 * e1 / p1 ** 2, 1000 * e2 / p2 ** 2)
        sep_au = 1000 / p1 * th
        g1, g2 = S["phot_g_mean_mag"][a].astype(float), S["phot_g_mean_mag"][b].astype(float)
        Mt = wbp.mass_of_MG(g1 - 5 * np.log10(dist / 10)) + wbp.mass_of_MG(g2 - 5 * np.log10(dist / 10))
        m = ((np.abs(S["b"][a]) > 15) & (g1 < 17) & (g2 < 17) & (dist >= lo) & (dist < hi)
             & (p1 / e1 >= 40) & (p2 / e2 >= 40) & (np.abs(d1 - d2) < np.minimum(4 * sd, 8))
             & (sep_au >= 300) & (sep_au < 30000) & (Mt > 0.464) & (Mt < 4.31))
        dpm = np.hypot(S["pmra"][a].astype(float) - S["pmra"][b], S["pmdec"][a].astype(float) - S["pmdec"][b])
        vsky = 4.74047 * dpm * dist / 1000
        vc = np.sqrt(wbp.G * Mt * wbp.MSUN / (sep_au * wbp.AU)) / 1e3
        dmu_orb = 0.44428 * p1 ** 1.5 * th ** -0.5
        vt = vsky / vc
        vtmax = 4.74047 * dmu_orb * dist / 1000 / vc
    return m, sep_au / 1000, Mt, vt, vtmax


def star_ok(S, a, b):
    return (S["ruwe"][a] < 1.4) & (S["ruwe"][b] < 1.4) & (S["ipd_frac_multi_peak"][a] <= 2) & (S["ipd_frac_multi_peak"][b] <= 2)


def binof(s):
    return np.searchsorted(EDGES, s, "right") - 1


def run(tag, out):
    c = CFG[tag]
    t0 = time.time()
    z = np.load(os.path.join(c["ext"], "stage_A.npz"))
    S = {k: z[k] for k in COLS}
    del z
    n = len(S["source_id"])
    P(f"[{tag}] stage A {n:,} stars ({REL(c['ext'])}); columns {', '.join(COLS)}")
    F = np.load(c["stageF"])
    a, b, th, R = F["a"], F["b"], F["th"], F["R"].astype(float).copy()
    if tag == "V":
        u = np.load(c["ux2R"])
        R[u["inwin"]] = np.where(np.isfinite(u["R"]), u["R"], R[u["inwin"]])
    m, s, Mt, vt, vtmax = precut(S, a, b, th, c["lo"], c["hi"])
    jb = binof(s)
    idx = np.flatnonzero(m & (jb >= 0) & (jb < NB))
    nfin = int(np.isfinite(R[idx]).sum())
    P(f"[{tag}] candidates {len(a):,}; passing pre-cuts at 0.3-30 kAU {len(idx):,}; with finite R {nfin:,} (KC3: "
      f"{'PASS' if nfin == len(idx) else 'FAIL'})")
    sumR = np.array([np.nansum(R[idx][jb[idx] == j]) for j in range(NB)])
    ncand = np.array([int(np.sum(jb[idx] == j)) for j in range(NB)])
    # KC1 / KC2: sample pairs among pre-cut candidates
    rows = list(csv.DictReader(open(c["cat"])))
    s1 = np.array([int(r["source_id1"]) for r in rows]); s2 = np.array([int(r["source_id2"]) for r in rows])
    ss = np.array([float(r["sep_kAU"]) for r in rows]); rc = np.array([float(r["R_chance"]) for r in rows])
    sid = S["source_id"]
    key_c = {(int(x), int(y)): i for i, x, y in zip(idx, sid[a[idx]], sid[b[idx]])}
    inr = (ss >= 0.3) & (ss < 30)
    found, rel = 0, []
    for k in np.flatnonzero(inr):
        i = key_c.get((s1[k], s2[k]), key_c.get((s2[k], s1[k])))
        if i is not None:
            found += 1
            if tag == "U" or ss[k] >= 2:
                if rc[k] > 0:
                    rel.append(abs(rc[k] - R[i]) / rc[k])
    P(f"[{tag}] KC1: sample pairs at 0.3-30 kAU found among pre-cut candidates {found:,} of {int(inr.sum()):,} "
      f"({'PASS' if found == int(inr.sum()) else 'FAIL'})")
    kc2 = float(max(rel)) if rel else float("nan")
    P(f"[{tag}] KC2: R of sample pairs vs stage F (U all bins, V 2-30 kAU): max relative difference {kc2:.2e} over {len(rel):,} "
      f"({'PASS' if kc2 < 1e-9 else 'FAIL'})")
    # shifted realisations
    nsh = np.zeros((NSHIFT, NB), int); nsh_ok = np.zeros((NSHIFT, NB), int)
    vts, ss_, vtm, rr = [], [], [], []
    for r in range(NSHIFT):
        if tag == "U":
            ze = np.load(c["stageE"])
            ea, eb, et = ze[f"a{r}"], ze[f"b{r}"], ze[f"th{r}"]
            del ze
        else:
            ze = np.load(os.path.join(c["stageE"], f"stage_E_r{r:02d}.npz"))
            ea, eb, et = ze["a"], ze["b"], ze["th"]
        me, se, Me, ve, vme = precut(S, ea, eb, et, c["lo"], c["hi"])
        je = binof(se)
        ii = np.flatnonzero(me & (je >= 0) & (je < NB))
        nsh[r] = np.bincount(je[ii], minlength=NB)[:NB]
        ok = star_ok(S, ea[ii], eb[ii])
        jj = ii[ok]
        nsh_ok[r] = np.bincount(je[jj], minlength=NB)[:NB]
        vts.append(ve[jj]); ss_.append(se[jj]); vtm.append(vme[jj]); rr.append(np.full(len(jj), r))
        del ea, eb, et, me, se, Me, ve, vme, je
    vts, ss_, vtm, rr = (np.concatenate(x) for x in (vts, ss_, vtm, rr))
    ncl = slice(0, NCL); nwd = slice(NCL, NB)
    res = dict(n_stars=n, n_candidates=int(len(a)), n_precut=int(len(idx)), n_precut_finite_R=nfin,
               KC1=dict(found=found, of=int(inr.sum())), KC2_max_rel=kc2, KC3=bool(nfin == len(idx)),
               sumR_precut=sumR.tolist(), n_precut_bin=ncand.tolist(),
               shifted_per_real_bin=(nsh.sum(0) / NSHIFT).tolist(), shifted_ok_per_real_bin=(nsh_ok.sum(0) / NSHIFT).tolist())
    kap = {}
    for nm, sl in (("close", ncl), ("wide", nwd)):
        N = nsh[:, sl].sum(); SR = sumR[sl].sum()
        k = (N / NSHIFT) / SR if SR > 0 else float("nan")
        kap[nm] = dict(shifted_total=int(N), shifted_per_real=N / NSHIFT, sumR_precut=float(SR), kappa=float(k),
                       kappa_err=float(k / math.sqrt(N)) if N > 0 else float("nan"))
        # information only (DEPARTURES D-RC1-01): R clipped at 1 (R > 1 is not a probability), and the count of R >= 1
        ii = idx[(jb[idx] >= sl.start) & (jb[idx] < sl.stop)]
        SRc = float(np.nansum(np.minimum(R[ii], 1.0)))
        kap[nm].update(sumR_clip1=SRc, kappa_clip1=float((N / NSHIFT) / SRc) if SRc > 0 else float("nan"),
                       n_R_ge_1=int(np.sum(R[ii] >= 1)), n_R_ge_0p01=int(np.sum(R[ii] >= 0.01)),
                       sumR_below_0p01=float(np.nansum(np.where(R[ii] < 0.01, R[ii], 0.0))))
    kb = []
    for j in range(NB):
        N = nsh[:, j].sum()
        kb.append(dict(shifted_per_real=N / NSHIFT, sumR_precut=float(sumR[j]), kappa=float((N / NSHIFT) / sumR[j]) if sumR[j] > 0 else float("nan"),
                       kappa_err=float((N / NSHIFT) / sumR[j] / math.sqrt(N)) if (N > 0 and sumR[j] > 0) else float("nan")))
    res.update(kappa_pool=kap, kappa_bin=kb)
    # control velocity sets per bin
    jc = binof(ss_)
    vq = []
    for j in range(NB):
        v = vts[jc == j]; q = (vts / vtm)[jc == j]
        vq.append(dict(n=int(len(v)), median=float(np.median(v)) if len(v) else float("nan"),
                       q25=float(np.quantile(v, 0.25)) if len(v) else float("nan"), q75=float(np.quantile(v, 0.75)) if len(v) else float("nan"),
                       frac_ge_6=float(np.mean(v >= 6)) if len(v) else float("nan"),
                       median_over_orbmax=float(np.median(q)) if len(q) else float("nan")))
    res["control_vt"] = vq
    out[tag] = res
    P(f"[{tag}] bin | pre-cut candidates | sum R | shifted / realisation | kappa (+-) | control set n | control vt median [q25, q75] | vt/vt_orbmax median")
    for j in range(NB):
        P(f"   {EDGES[j]:5.2f}-{EDGES[j + 1]:5.2f} | {ncand[j]:7,d} | {sumR[j]:9.3f} | {nsh[:, j].sum() / NSHIFT:9.3f} | "
          f"{kb[j]['kappa']:7.3f} +- {kb[j]['kappa_err']:.3f} | {vq[j]['n']:6,d} | {vq[j]['median']:.3f} [{vq[j]['q25']:.3f}, {vq[j]['q75']:.3f}] | "
          f"{vq[j]['median_over_orbmax']:.3f}")
    for nm in kap:
        P(f"[{tag}] kappa {nm}: shifted {kap[nm]['shifted_per_real']:.3f} per realisation / sum R {kap[nm]['sumR_precut']:.3f} = "
          f"{kap[nm]['kappa']:.3f} +- {kap[nm]['kappa_err']:.3f}; information (D-RC1-01): sum min(R, 1) {kap[nm]['sumR_clip1']:.3f} -> "
          f"kappa_clip1 {kap[nm]['kappa_clip1']:.3f}; candidates with R >= 1: {kap[nm]['n_R_ge_1']}, R >= 0.01: {kap[nm]['n_R_ge_0p01']}; "
          f"sum R over R < 0.01: {kap[nm]['sumR_below_0p01']:.3f}")
    P(f"[{tag}] done in {time.time() - t0:.0f} s")
    del S, F, R
    return dict(vt=vts.astype(np.float32), s=ss_.astype(np.float32), vtmax=vtm.astype(np.float32), r=rr.astype(np.int8))


def main():
    P("DR4RC1 control catalogue (criteria f51b816ef2). POST HOC, information only. kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.")
    out = {"criteria_commit": "f51b816ef2"}
    arrs = {}
    for t in ("U", "V"):
        d = run(t, out)
        for k, v in d.items():
            arrs[f"{t}_{k}"] = v
    np.savez_compressed(os.path.join(HERE, "rc1_control.npz"), **arrs)
    json.dump(out, open(os.path.join(HERE, "rc1_control.json"), "w"), indent=1)
    open(os.path.join(HERE, "rc1_control.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
