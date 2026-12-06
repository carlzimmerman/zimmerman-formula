#!/usr/bin/env python3
"""DR4PG5 information line I2 (DEPARTURES.md D4; information only, gates nothing): 300 more planted skies per family
(k = 100-399, natural next seeds) and a +0.2 planted-offset twin (P_TP6c seeds k = 400-499 at A = 1.2), fitted with the
32,768- and 4,096-sky TP6c tables (histogram groups 0-7 regenerated from the same seeds); biases on the original 100, the
new 300 and all 400 with standard errors, in the ladder's 2,048-sky sigma-bar units.  Mock skies only.
  caffeinate -i nice -n 17 python3 -I -B pg5_i2.py --step skies|hist|fits|report
POST HOC (the data velocities were seen by DR4PG1), information only. Registered label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, json, math, os, time
import multiprocessing as mp
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pg5_stage1 as S  # noqa: E402
sys.path.pop(0)
L, RUN, Q, R = S.L, S.RUN, S.Q, S.R
NEW = {"I2P_TP6c": ("P_TP6c", 100, 300, 1.0), "I2K8f_TP6c": ("K8f_TP6c", 100, 300, float(R.A_K8F["TP6c"])),
       "I2TWIN_P_TP6c": ("P_TP6c", 400, 100, 1.2)}
lines = []


def out(s=""):
    print(s, flush=True); lines.append(s)


def sky_job(arg):
    t, fam, ch = arg
    path = L.sky4_path(t, fam, ch)
    if os.path.exists(path):
        return str(arg), 0.0, L.rss_gb()
    t0 = time.time()
    base_fam, k0, n, A = NEW[fam]
    GLs = L.gls(t)
    ks = range(k0 + ch * L.CHUNK, k0 + min(n, (ch + 1) * L.CHUNK))
    V = np.empty((len(ks), GLs["n"]), np.float32); C = np.empty_like(V, dtype=np.int8); B = np.empty_like(V, dtype=np.int8)
    for j, k in enumerate(ks):
        if fam == "I2P_TP6c":
            V[j], C[j], B[j], _ = Q.make_sky(GLs, t, base_fam, k)
        elif fam == "I2K8f_TP6c":
            V[j], C[j], B[j], _ = R.make_sky3(GLs, t, base_fam, k)
        else:      # twin: DR4PG2's P_TP6c seed rule, template at A = 1.2
            seed = Q.sky_seed(t, base_fam, k)
            bd = L.PZ.base_draws(GLs, seed)
            srng = np.random.default_rng([seed, 77, 0])
            crng = np.random.default_rng([seed, 600 + Q.FAMID[base_fam]])
            o, st, _ = R.sky_cx_A(GLs, bd, srng, *L.PZ.WIN[t], pop=L.T.pop_of("TW0"), crng=crng, tmpl=L.TEMPL["TP6c"], A=A)
            V[j] = np.asarray(o["vt"], np.float32)
            C[j] = st["has1"].astype(np.int8) + 2 * st["has2"].astype(np.int8)
            B[j] = Q.ruwe_bin(st["ruwe_max"])
    tmp = path[:-4] + ".tmp.npz"
    np.savez(tmp, vt=V, code=C, rb=B); os.replace(tmp, path)
    return str(arg), time.time() - t0, L.rss_gb()


def step_skies():
    os.makedirs(L.SKIES4, exist_ok=True)
    jobs = [(t, fam, ch) for t in L.TAGS for fam in NEW for ch in range((NEW[fam][2] + L.CHUNK - 1) // L.CHUNK)]
    np_ = S.nproc_now(); RUN.guarded = S.guard_factory(np_)
    cpu, wall, peak = RUN.pool_run(sky_job, jobs, np_)
    out(f"I2 skies: {len(jobs)} chunks, cpu {cpu:.0f} s, wall {wall:.0f} s, peak resident {peak:.2f} GB")


def step_hist():
    S.NGROUP = 8
    S.step_hist()


def step_fits():
    fz = L.frozen()
    for tag in (32768, 4096):
        S.build(tag)
        RUN.row_of("TP6c", fz["tau"], tag, fz["cfac"])
        ts = []
        for fam in NEW:
            ts += RUN.task(f"I2_{fam}_K{tag}", "fresh", fam, "TP6c", "LC", NEW[fam][2], fz["tau"], K=tag, cfac=fz["cfac"])
        np_ = S.nproc_now(); RUN.guarded = S.guard_factory(np_)
        cpu, wall, peak = RUN.first_then_rest(ts, np_)
        out(f"I2 fits K = {tag}: cpu {cpu:.0f} s, wall {wall:.0f} s, peak resident {peak:.2f} GB, {np_} processes")
        os.remove(S.table_path(tag))


def load_name(name, nsk):
    d, _ = RUN.load(RUN.task(name, "fresh", "x", "TP6c", "LC", nsk, 0.0))
    return d["A"]


def step_report():
    fz = L.frozen()
    d1 = json.load(open(os.path.join(L.HERE, "pg5_stage1.json")))
    res = {}
    out("")
    out("== I2 (information only; D4): planted-sky bias on the original 100, the new 300 and all 400, in 2,048-sky sigma-bar ==")
    for fam, truth, newfam in (("P_TP6c", 1.0, "I2P_TP6c"), ("K8f_TP6c", float(R.A_K8F["TP6c"]), "I2K8f_TP6c")):
        sb = d1["known"]["fits"]["2048"][fam]["sbar"]
        for tag in (4096, 32768):
            A_old = load_name(f"S1_{fam}_K{tag}", 100)
            A_new = load_name(f"I2_{newfam}_K{tag}", 300)
            A_all = np.concatenate([A_old, A_new])
            row = {}
            for lab, A in (("original 100", A_old), ("new 300", A_new), ("all 400", A_all)):
                b = (np.mean(A) - truth) / sb; se = np.std(A, ddof=1) / math.sqrt(len(A)) / sb
                row[lab] = dict(b=float(b), se=float(se), n=len(A))
                out(f"  {fam:9s} K = {tag:5d} {lab:12s}: b {b:+.3f} +- {se:.3f} (n {len(A)})")
            res[f"{fam}_{tag}"] = row
            if tag == 32768:
                b, se = row["new 300"]["b"], row["new 300"]["se"]
                rd = ("the new 300 alone read within 2 standard errors of zero" if abs(b) <= 2 * se else
                      "the new 300 alone reproduce a positive level more than 2 standard errors from zero" if b > 0 else
                      "the new 300 alone read a negative level more than 2 standard errors from zero")
                res[f"{fam}_reading"] = rd
                out(f"  {fam:9s} K = 32,768 reading (frozen in D4): {rd}")
    # twin
    A_tw = load_name("I2_I2TWIN_P_TP6c_K32768", 100)
    sb = d1["known"]["fits"]["2048"]["P_TP6c"]["sbar"]
    b_tw = (np.mean(A_tw) - 1.0) / sb; se_tw = np.std(A_tw, ddof=1) / 10 / sb
    A_new = load_name("I2_I2P_TP6c_K32768", 300)
    expect = 1.2 + (np.mean(A_new) - 1.0)
    se_expect = math.hypot(np.std(A_tw, ddof=1) / 10, np.std(A_new, ddof=1) / math.sqrt(300))
    shows = b_tw > 2 * se_tw and abs(np.mean(A_tw) - expect) <= 2 * se_expect
    out(f"  twin (+0.2 planted at A = 1.2, read against truth 1, K = 32,768): b {b_tw:+.3f} +- {se_tw:.3f}; mean A {np.mean(A_tw):.4f} "
        f"against expected {expect:.4f} +- {se_expect:.4f}: {'SHOWS the offset, as it must' if shows else 'DOES NOT show it'}")
    res["twin"] = dict(b=float(b_tw), se=float(se_tw), meanA=float(np.mean(A_tw)), expect=float(expect), shows=bool(shows))
    json.dump(res, open(os.path.join(L.HERE, "pg5_i2.json"), "w"), indent=1)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--step", required=True)
    a = ap.parse_args()
    cfg = L.light_cfg(); RUN.G["cfg"] = cfg; RUN.G["base"] = Q.Row(cfg)
    os.makedirs(RUN.FITS, exist_ok=True)
    t0 = time.time()
    {"skies": step_skies, "hist": step_hist, "fits": step_fits, "report": step_report}[a.step]()
    out(f"[I2 {a.step}] wall {time.time() - t0:.0f} s. " + L.HDR)
    open(os.path.join(L.HERE, f"pg5_i2_{a.step}.out"), "a").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
