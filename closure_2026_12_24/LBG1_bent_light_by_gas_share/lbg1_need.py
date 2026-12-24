"""LBG1 after the reading, no vote: how many lenses would decide, and how far star masses wrong by colour fake a slope when hydrogen is measured. Reads no shear towards the lenses."""
from lbg1_light import *; import pandas as pd
s, o = Set(), Own(); d = pd.read_pickle(os.path.join(E, "lsp1", "discs.pkl")); gr = d.gr.values.astype(float)[o.I]; w = o.O[:, 2]
for nm, t in (("CIG2, blue against red (1.10 dex per magnitude)", TILT), ("CIGALE less catalogue inside star-forming lenses (0.29)", .29)):
    a = Set(tilt=t); f1 = s.fit(s.O[:, 2] * a.T)[0]; lt = o.lm + t * (gr - np.nanmedian(gr)); T = tab(np.log10(10 ** lt + 10 ** (o.lm + o.g)), LAW["canonical"])[:, o.rg]; T = np.where(np.isfinite(T), T, o.T); say(f"fake slope from the law's light, masses wrong by {nm}: share predicted {f1:+.3f}, share measured {o.fit(w * T)[0]:+.3f}")
sp = lambda q: np.sqrt(np.average(q.x ** 2, weights=(q.O[:, 2] * q.T ** 2).sum(1)))
e1, e2 = .176, .39; say(f"spread of share {sp(s):.3f} predicted, {sp(o):.3f} measured. To reach 0.04 (three errors on -0.12): predicted shares {len(s.x) * (e1 / .04) ** 2 / 1e6:.1f} million lenses, measured shares at these nearby distances {len(o.x) * (e2 / .04) ** 2 / 1e3:.0f} thousand discs, both at the source counts of KiDS and DECADE")
say(f"if the lenses of this lane had their hydrogen measured: patch error {e1 * sp(s) / sp(o):.3f}, count for 0.04: {len(s.x) * (e1 * sp(s) / sp(o) / .04) ** 2 / 1e6:.2f} million")
open(os.path.join(H, "lbg1_need.out"), "w").write("\n".join(OUT) + "\n")
