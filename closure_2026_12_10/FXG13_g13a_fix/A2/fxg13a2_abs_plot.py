#!/usr/bin/env python3
"""FXG13 A2, information plot (D2): U's single quantity in absolute units, Mph(x_ta) = cold charge per baryon at r_ta,
against log M_b, from fxg13a2.json (no chain run). Groups: Mph(x_ta) = (Mph(x_ta)/X) * X from FXG11's read-only
functions; clusters: 5.41 * (FXG11 fn value) per row. Demands: G11a (1 + q) X per bin (FXG11 A1); G13a lambda_req *
the chain's record share at r_ta (uniform-factor equivalent). The record's own charge per baryon is drawn for both.
Information only; adopts nothing; changes no gate word."""
import importlib.util, json, os
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
J = json.load(open(os.path.join(HERE, "fxg13a2.json")))
spec = importlib.util.spec_from_file_location("fxg11_u", os.path.join(REPO, "closure_2026_12_10", "FXG11_g11a_fix", "fxg11_u.py"))
U = importlib.util.module_from_spec(spec); spec.loader.exec_module(U)
LGB = [10.223, 10.731, 10.963, 11.161]; Q = [2.01, 0.801, 0.74, 0.676]; HOF = {"canonical": "h0672", "alt": "h0686"}
fig, ax = plt.subplots(1, 2, figsize=(12, 4.8), sharey=True); OUT = {}
for k, ft in enumerate(("canonical", "alt")):
    A = ax[k]; lg = np.array(J["curve"][ft]["lgMb"]); X = np.array([U.node(10 ** x, ft)["X"] for x in lg])
    mph_g = np.array(J["curve"][ft]["u_share_node"]) * X
    A.semilogy(lg, mph_g, "-", color="#2a6f97", lw=2, label="U: Mph(x_ta) per baryon (groups/galaxies, RGK1 node)")
    A.semilogy(lg, X, "--", color="#2a6f97", lw=1, label="record: X per baryon (galaxy regions)")
    cr = [r for r in J["cluster_rows"] if r["foot"] == ft and not r["xcop"]]; xr = [r for r in J["cluster_rows"] if r["foot"] == ft and r["xcop"]]
    A.scatter([r["lgMbt"] for r in cr], [5.41 * r["fxg11_fn"] for r in cr], s=6, color="#c44536", alpha=0.35, label="U: Mph(x_ta) per baryon (KiDS clusters)")
    A.scatter([r["lgMbt"] for r in xr], [5.41 * r["fxg11_fn"] for r in xr], s=30, marker="D", color="#772e25", label="U: X-COP")
    sh = J["clusters"][f"KiDS|{ft}|0.034"]["chain_share_median"]; mlg = float(np.median([r["lgMbt"] for r in cr]))
    A.hlines(sh, 12.2, 15.0, color="#c44536", ls="--", lw=1, label=f"record: ZN4 chain cold at r_ta per baryon ({sh:.2f})")
    A.hlines(5.41, 12.2, 15.0, color="0.5", ls=":", lw=1, label="5.41 (FXG11 fn's denominator)")
    if ft == "canonical":
        A.scatter(LGB, [(1 + q) * U.node(10 ** l, ft)["X"] for q, l in zip(Q, LGB)], s=60, marker="s", facecolor="none", edgecolor="k", lw=1.5, label="G11a demand (1 + q) X")
    lk = J["link"][f"{ft}|0.034|{HOF[ft]}"]
    A.errorbar([mlg], [lk["lambda_req_ZN4"] * sh], yerr=[[0], [(lk["lambda_hi_ZN4"] - lk["lambda_req_ZN4"]) * sh]], fmt="^", ms=10, color="#e09f3e", capsize=4,
               label="G13a demand: lambda_req x record share (uniform-factor equivalent)")
    OUT[ft] = dict(groups_mph_at_bins=[float(np.interp(l, lg, mph_g)) for l in LGB], g11a_demand_abs=[(1 + q) * U.node(10 ** l, ft)["X"] for q, l in zip(Q, LGB)],
                   clusters_mph_median=float(np.median([5.41 * r["fxg11_fn"] for r in cr])), g13a_demand_abs=lk["lambda_req_ZN4"] * sh,
                   g13a_window_top_abs=lk["lambda_hi_ZN4"] * sh, chain_share=sh)
    A.set_title(f"{ft} footing"); A.set_xlabel("log10 M_b [Msun]"); A.grid(alpha=0.3, which="both")
    if k == 0: A.set_ylabel("cold charge per baryon at r_ta")
    A.legend(fontsize=6.3, loc="lower left")
fig.suptitle("FXG13 A2 (information, D2): Model U's single quantity Mph(x_ta) in absolute units, with the G11a and G13a demands", fontsize=10)
fig.tight_layout(); fig.savefig(os.path.join(HERE, "fxg13a2_curve_abs.png"), dpi=130)
json.dump(OUT, open(os.path.join(HERE, "fxg13a2_abs_plot.json"), "w"), indent=1); print(json.dumps(OUT, indent=1))
