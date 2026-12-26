"""STW1, the reader's own check: share of the 'new' discs, as found and after the recipe, that GSH1 had read for its gas trend. Writes nothing."""
import os, sys; sys.dont_write_bytecode = True
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))) + "/"; sys.path.insert(0, R + "closure_2026_12_25/STW1_same_discs_two_ways/")
import numpy as np, pandas as pd, stw1_a1 as A
z = np.load(R + "_external_data/gsh1/fashi.npz", allow_pickle=True); L = pd.read_pickle(R + "_external_data/lsp1/radio_all.pkl").drop_duplicates("k")
V = A.radio(); Q = L.set_index("k").reindex(V["k"]); ids = pd.to_numeric(Q.id).values
inc = pd.Series(L.inc.values, index=pd.to_numeric(L.id.where(L.tel == "F"), errors="coerce")); inc = inc[inc.index.notna()]; i = inc[~inc.index.duplicated()].reindex(z["n"]).values; mb = np.log10(10 ** np.nan_to_num(z["msS"], nan=0) + 1.33 * 10 ** z["mhi"])
g = ~z["seen"] & (z["D"] > 15) & (z["snr"] >= 15) & (z["eW"] < .1 * z["W"]) & (z["ebv"] < .15) & (z["comp"] == 0) & np.isfinite(z["msS"]) & (mb > 9) & (mb < 11.5) & (i >= 45) & (i <= 80); G = z["n"][g]
for t, k in (("as found (in the star-mass range, own as-found reading)", A.in_range(A.radio(mend=False)) if "mend" in A.radio.__code__.co_varnames else A.in_range(V)), ("after the recipe", A.in_range(V) & A.safe(V))):
    if len(k) == len(ids): print(f"{t}: {k.sum()} new discs, of them among GSH1's {np.isin(ids[k], G).sum()} ({np.isin(ids[k], G).mean():.2f})")
print(A.radio.__code__.co_varnames[:8])
