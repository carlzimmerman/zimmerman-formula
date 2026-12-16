"""LSI1 diagnostic (information only, after the one grade; changes no word): lens-only and random-only ESD, pooled
over B21 mass bins, per radius, for ISO1, PHOTO and KLG1's HF230 on the same Legacy shear; plus the random points' sky."""
import numpy as np
R = "../../real_research/data/lensing_rar"
S = np.load(R + "/lsi1/lsi1_perlens_MAIN.npz"); L = np.load("lsi1_lenses.npz"); K = np.load(R + "/klg1_kids_legacy/klg1_perlens_LEGACY.npz")
hf = np.load("../../closure_2026_11_19/LTP1_late_type_lensing_prediction/evidence/hostfree.npz")["dmin"] >= 230
KG = float(S["KG2SUN"]); Re = S["R_edges"]; Rc = np.sqrt(Re[1:] * Re[:-1])
def pr(A, m, p, w="WW"):
    return A[p][m].sum(0) / A[w][m].sum(0) * KG, A["R" + p][m].sum(0) / A["R" + w][m].sum(0) * KG
inb = (L["logM"] >= 8.5) & (L["logM"] < 11)
print("R [Mpc]      " + " ".join(f"{r:6.3f}" for r in Rc))
for nm, A, m in (("ISO1", S, L["m_ISO1"].astype(bool) & inb), ("PHOTO", S, L["m_PHOTO"].astype(bool) & inb), ("KLG1 HF230", K, hf)):
    t, r = pr(A, m, "WGt"); x, rx = pr(A, m, "WGx")
    print(f"{nm:11s} lens t " + " ".join(f"{v:6.2f}" for v in t)); print(f"{'':11s} rand t " + " ".join(f"{v:6.2f}" for v in r))
    print(f"{'':11s} lens x " + " ".join(f"{v:6.2f}" for v in x)); print(f"{'':11s} rand x " + " ".join(f"{v:6.2f}" for v in rx))
print("lens z median ISO1", np.median(L["z"][L["m_ISO1"]]), " KLG1 HF230", np.median(np.load(R + "/lr_lenses.npz")["z"][hf]))
print("N sources per lens (all bins) ISO1 median", np.median(S["NN"][L["m_ISO1"].astype(bool)].sum(1)), " KLG1", np.median(K["NN"][hf].sum(1)))
