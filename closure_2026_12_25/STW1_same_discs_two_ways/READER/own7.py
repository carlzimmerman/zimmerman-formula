"""STW1, the reader's own check: how many of the 'new' discs had GSH1 used for the very gas trend that PLG1's line 3 compares with; and colours of own and new discs. Writes nothing."""
import os, sys, math; sys.dont_write_bytecode = True
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))) + "/"; sys.path.insert(0, R + "closure_2026_12_25/STW1_same_discs_two_ways/")
import numpy as np, pandas as pd, stw1_a1 as A
from scipy.spatial import cKDTree
z = np.load(R + "_external_data/gsh1/fashi.npz", allow_pickle=True); print({k: (z[k].shape, str(z[k].dtype)) for k in z.files}.__repr__()[:1500])
V = A.radio(); k = A.in_range(V) & A.safe(V); f = A.catalogue(); L = pd.read_pickle(R + "_external_data/lsp1/radio_all.pkl"); print(list(L.columns)[:40], len(L), L.tel.value_counts().to_dict())
Q = L.drop_duplicates("k").set_index("k").reindex(V["k"]); ids = pd.to_numeric(Q.id).values
for key in z.files:
    a = z[key]
    if a.ndim == 1 and np.issubdtype(a.dtype, np.integer) and len(a) > 5000: print(key, "as FASHI ids: of the new discs after the recipe", np.isin(ids[k], a).sum(), "of", k.sum(), "| of all new", np.isin(ids, a).sum(), "of", len(ids), "| GSH1 rows", len(a))
S = pd.read_pickle(R + "_external_data/lsp1/spinners.pkl"); O = A.radio(new=False); ko = A.in_range(O) & A.safe(O); kk = lambda V: V["gr"] - np.mean([A.kc(a, V["z"], np.clip(V["gr"], 0, 1.1)) - A.kc(b, V["z"], np.clip(V["gr"], 0, 1.1)) for a, b in (("g_tab4", "r_tab5"), ("g_tab13", "r_tab14"))], 0)
print(f"g - r, middle, weighted, redshift taken out: PLG1's own {A.middle(kk(O)[ko], O['wt'][ko]):.3f} ({np.median(kk(O)[ko]):.3f} unweighted), new {A.middle(kk(V)[k], V['wt'][k]):.3f} ({np.median(kk(V)[k]):.3f}); as seen: own {np.median(O['gr'][ko]):.3f}, new {np.median(V['gr'][k]):.3f}")
