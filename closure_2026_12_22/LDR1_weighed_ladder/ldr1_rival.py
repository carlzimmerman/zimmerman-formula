#!/usr/bin/env python3
"""LDR1 the rival: UniverseMachine DR1 through the same selection and fit (WFI2's mock, read only). python3 -W ignore -B ldr1_rival.py -> tmp/rival.json. No real companion speed is read. "Ordinary halos" are the simulation's; nothing here is used on the framework's side. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from ldr1_core import *; sys.path.insert(0, os.path.join(RL, "closure_2026_12_22", "WFI2_same_average_company")); import wfi2_lib as W2; TMP = os.path.join(HL, "tmp")
if __name__ == "__main__":
    raw = W2.cat(); h = np.load(os.path.join(X1, "hosts.npz")); raw[3] = h["lmD"]; W2.cat = lambda: raw                       # star masses on DESI's one scale (A1)
    T, sc = W2.mock(); out = {}; rem = sc["far"]; acc = []
    for t in T:
        lm, lj = W2.remap(t["lms"], rem), W2.remap(t["lmjs"], rem); I = t["I"]; near = np.zeros(len(lm), bool); near[I[lj > lm[I] - .5]] = True; ok = ~near & (t["ss"] < -11.) & (lm >= BINS[0]) & (lm < BINS[-1]); k = ok[I] & (lj <= lm[I] - .5) & (t["R"] < 450) & (t["R"] >= 30); acc.append((lm, ok, I[k], t["R"][k], t["dv"][k], (lj - lm[I])[k], np.log10(t["Mv"])))
    off = np.cumsum([0] + [len(a[0]) for a in acc]); S = dict(lm=np.concatenate([a[0] for a in acc]), ok=np.concatenate([a[1] for a in acc]), i=np.concatenate([a[2] + o for a, o in zip(acc, off)]), R=np.concatenate([a[3] for a in acc]).astype(float), dv=np.concatenate([a[4] for a in acc]).astype(float), dl=np.concatenate([a[5] for a in acc])); S["red"] = np.ones(len(S["lm"]), bool); mv = np.concatenate([a[6] for a in acc]); r = []
    for b, sel in enumerate(bins(S)):
        o = need(S, sel, nb=60, full=False, W=1500.); l = np.log(o["N"]); q = o["H"]; r.append(dict(N=o["N"][0].tolist(), e=l[1:].std(0).tolist(), kms=float(o["kms"][0]), hosts=o["hosts"], pairs=o["pairs"], lm=o["lm"], halo=float(np.median(mv[q])))); print(f"ordinary halos {BINS[b]:.1f}-{BINS[b + 1]:.1f}: hosts {o['hosts']:,}, pairs {o['pairs']:,}, companions {o['kms'][0]:.0f} km/s, star masses the law would seem to need {o['N'][0, 0]:.2f} / {o['N'][0, 1]:.2f} (+- {l[1:, 0].std():.2f} in ln), median halo {np.median(mv[q]):.2f}", flush=True)
    json.dump(r, open(os.path.join(TMP, "rival.json"), "w"))
