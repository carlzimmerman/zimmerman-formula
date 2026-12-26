"""STW1, the reader's own check: overlap of the 'new' discs with the discs on which GSH1 read its -0.062. Writes nothing."""
import os, sys; sys.dont_write_bytecode = True
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))) + "/"; sys.path.insert(0, R + "closure_2026_12_25/STW1_same_discs_two_ways/")
import numpy as np, pandas as pd, stw1_a1 as A
z = np.load(R + "_external_data/gsh1/fashi.npz", allow_pickle=True); L = pd.read_pickle(R + "_external_data/lsp1/radio_all.pkl").drop_duplicates("k"); V = A.radio(); k = A.in_range(V) & A.safe(V); Q = L.set_index("k").reindex(V["k"]); ids = pd.to_numeric(Q.id).values
inc = pd.Series(L.inc.values, index=pd.to_numeric(L.id.where(L.tel == "F"), errors="coerce")); inc = inc[inc.index.notna()]
i = inc[~inc.index.duplicated()].reindex(z["n"]).values; mb = np.log10(10 ** np.nan_to_num(z["msS"], nan=0) + 1.33 * 10 ** z["mhi"])
g = ~z["seen"] & (z["D"] > 15) & (z["snr"] >= 15) & (z["eW"] < .1 * z["W"]) & (z["ebv"] < .15) & (z["comp"] == 0) & np.isfinite(z["msS"]) & (mb > 9) & (mb < 11.5) & (i >= 45) & (i <= 80)
G = z["n"][g]; print(f"discs of FASHI with GSH1's cuts, tilt from the radio table: {g.sum()} (GSH1 has 8,523)")
print(f"new discs after the recipe that are among them: {np.isin(ids[k], G).sum()} of {k.sum()}; PLG1's own FASHI discs among them:", end=" ")
O = A.radio(new=False); ko = A.in_range(O) & A.safe(O); io = pd.to_numeric(L.set_index("k").reindex(O["k"]).id).values; print(np.isin(io[ko], G).sum(), "of", ko.sum(), f"; so of GSH1's {g.sum()}, {np.isin(G, ids).sum()} are 'new' and {np.isin(G, io).sum()} PLG1's own")
