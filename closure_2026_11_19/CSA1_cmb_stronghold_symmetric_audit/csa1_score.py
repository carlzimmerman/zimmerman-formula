#!/usr/bin/env python3
"""CSA1: one table of every CMB fit (graded and post hoc) with its BAO prediction (BAO errors only, no refit), its H0
pull against SH0ES (literature, Riess et al. 2022; sigma_H0 from the Hessian where one exists) and its implied a0 /
kappa. kappa = 1/2 FITTED; X = 5.41 FITTED; not theory closed."""
import os, sys, json, math
sys.dont_write_bytecode = True
os.environ.setdefault("CSA1_REF", "L6P")
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import csa1_late as L
rows = {}
sig = {"L6P": L.load("hess_H1.json")["sig_derived"][0], "L6T": L.load("hess_H1_L6T.json")["sig_derived"][0]} if os.path.exists(os.path.join(L.PARTS, "hess_H1_L6T.json")) else {"L6P": L.load("hess_H1.json")["sig_derived"][0]}
sig["B6P"] = sig["L6P"]
for f in ("L6P", "B6P", "N1", "L7A", "L6T", "B5c", "B5a", "B5cT", "B5aT"):
    p = os.path.join(L.PARTS, f"fit_{f}.json")
    if not os.path.exists(p): rows[f] = "NOT RUN"; continue
    d = json.load(open(p)); pr = d["pars"]; m = L.camb_bao(pr); r = L.BD - m; c = float(r @ L.BCi @ r)
    tp = ((pr["tau"] - 0.0532) / 0.0066) ** 2; H0 = 100 * pr["h"]; s = sig.get(f, 0.0)
    a0c, a0a = L.a0_today(pr["h"], pr["ob"] + pr["oc"])
    rows[f] = dict(k=len(d["names"]), chi2_PA=d["chi2"]["PA"], tau=pr["tau"], tau_prior_chi2=tp, H0=H0, X=pr["oc"] / pr["ob"],
                   bao_chi2=c, bao_sigma=L.sig_from_chi2(c, 13), H0_pull=(L.SH0ES[0] - H0) / math.hypot(L.SH0ES[1], s), sigma_H0_used=s,
                   a0_canon_def=a0c, a0_alt_def=a0a, kappa_implied_canon=0.5 * L.FOOT["canonical"] / a0c, kappa_implied_alt=0.5 * L.FOOT["alt"] / a0a)
    print(f"{f:5s} k {rows[f]['k']} PA {d['chi2']['PA']:.3f} tau {pr['tau']:.4f} (prior chi2 {tp:.2f}) H0 {H0:.2f} X {rows[f]['X']:.3f} "
          f"BAO {c:.2f}/13 ({rows[f]['bao_sigma']:.2f} sig) H0 pull {rows[f]['H0_pull']:.2f} kappa_c {rows[f]['kappa_implied_canon']:.4f} kappa_a {rows[f]['kappa_implied_alt']:.4f}", flush=True)
rows["note"] = "BAO errors only, no CMB propagation, no refit; SH0ES from the literature. " + L.NOTE
L.dump("score_all.json", rows)
