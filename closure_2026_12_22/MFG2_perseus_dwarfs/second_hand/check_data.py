#!/usr/bin/env python3
"""MFG2 second hand: do the 59 rows of mfg2_data.json repeat the published values? Which galaxies have a radius? Reads the answers of VizieR in cache/. Information only."""
import json, os, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); P = lambda *a: os.path.join(H, *a)
def tsv(f):
    L = [l.rstrip("\n").split("\t") for l in open(f) if l.strip() and not l.startswith("#")]; return [dict(zip(L[0], [c.strip() for c in l])) for l in L[3:]]
fl = lambda s: float(s) if s not in ("", None) else np.nan
if __name__ == "__main__":
    A = {r["Euclid"]: r for r in tsv(P("cache", "a184.tsv"))}; M = {r["ID"]: r for r in tsv(P("cache", "a12.tsv"))}; R = json.load(open(P("..", "mfg2_data.json")))["R"]; S = {g["id"]: g for g in json.load(open(P("..", "mfg2_sample_blind.json")))["galaxies"]}
    print("rows", len(A), "with N", sum(fl(r["NGC"]) == fl(r["NGC"]) for r in A.values()), "with a radius", sum(fl(r["RGC"]) == fl(r["RGC"]) for r in A.values()))
    d = [max(abs(np.array(v) - [fl(A[k][c]) for c in ("RGC", "E_RGC", "e_RGC")])) for k, v in R.items()]; d2 = [max(abs(S[k]["Re"] - fl(A[k]["Re"])), abs(S[k]["logM"] - fl(A[k]["logMstar"]))) for k in R]
    print("59 rows: largest difference in R_GC and errors %.1e, in size and mass %.1e" % (max(d), max(d2)))
    al = [r for r in A.values() if fl(r["RGC"]) == fl(r["RGC"])]; rg, er, re_, lm, n = np.array([[fl(r[c]) for c in ("RGC", "E_RGC", "Re", "logMstar", "NGC")] for r in al]).T
    print("all radii: median %.2f, range %.2f to %.2f; largest upper error %.2f; median upper error/radius %.2f" % (np.median(rg), rg.min(), rg.max(), er.max(), np.median(er / rg)))
    print("Re(A184)/Re(A12) unit check, first 5:", [(fl(A[k]["Re"]), fl(M[k]["Re"])) for k in list(R)[:5]])
    print("\nwho gets a radius, same cuts otherwise (cut2 empty), by mass:")
    C = [g for g in S.values() if g["cut2"] == ""]
    for a, b in ((7, 7.6), (7.6, 8), (8, 8.5), (8.5, 9), (9, 9.7)): k = [g for g in C if a <= g["logM"] < b]; h = [g["radius"] for g in k]; f = lambda q, c: np.median([g[c] for g in k if g["radius"] == q]) if any(g["radius"] == q for g in k) else np.nan; print("  log M %.1f-%.1f: %2d of %2d get one | median N with/without %.0f / %.0f | median R_e %.2f / %.2f" % (a, b, sum(h), len(h), f(True, "NGC"), f(False, "NGC"), f(True, "Re"), f(False, "Re")))
    print("\ncounts inside R_e/3 (nucleus counted) of the other paper, for the 59: NNSC+GV", sorted([(M[k]["NNSC+GV"]) for k in R])[-10:], "mean", np.mean([fl(M[k]["NNSC+GV"]) for k in R]))
    y = np.array([np.log(R[k][0] / S[k]["Re"]) for k in R]); m = np.array([S[k]["logM"] for k in R]); nu_ = np.array([S[k]["nuc"] for k in R]); rr = np.array([R[k][0] for k in R])
    for nm, k in (("below 1e8", m < 8), ("1e8 to 4e8", (m >= 8) & (m < 8.6)), ("above 4e8", m >= 8.6)): print("  R_GC/R_e, %s: n %d, median %.2f, 16-84%% %.2f-%.2f, least %.2f; R_GC median %.2f, least %.2f kpc" % (nm, k.sum(), np.exp(np.median(y[k])), *np.exp(np.quantile(y[k], [.16, .84])), np.exp(y[k].min()), np.median(rr[k]), rr[k].min()))
