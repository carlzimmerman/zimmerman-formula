"""LSP1: sources round the lenses over sources round random points (counts and weights only, no shear)"""
from lsp1_grade import *; F = Field(); print("rings", ED)
for sk, (I, O, R) in F.Q.items():
    for i in range(6):
        k = F.d.cl.values[I] == i; r = [O[b][k][:, 2].sum(0) / (R[:, b][:, k][:, :, 2].sum((0, 1)) / F.NR_) for b in range(O.shape[0])]; print(sk, i, " | ".join(" ".join(f"{v:.2f}" for v in x) for x in r))
T = table(); Q = load_sums(T); ok, _ = lone(T, .5, 1000., .3)
for sk, (I, O, R) in Q.items():
    for nm in ("radio", "optical"): k = (T.kind.values[I] == nm) & ok[I]; r = [O[b][k][:, 2].sum(0) / (R[:, b][:, k][:, :, 2].sum((0, 1)) / 24) for b in range(O.shape[0])]; print("own spin", sk, nm, k.sum(), " | ".join(" ".join(f"{v:.2f}" for v in x) for x in r))
print("edge of the discs, kpc:", (T.r26 * T.D / (1 + T.z) / 206.265).groupby(T.kind).describe()[["25%", "50%", "75%"]].round(1).to_string())
