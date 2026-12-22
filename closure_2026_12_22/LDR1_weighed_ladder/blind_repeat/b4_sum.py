"""collect the mock parts (the 6-mock pilot is left out)"""
from b_common import *
import glob
out = []; D = {}
for f in sorted(glob.glob(os.path.join(CACHE, "mock_*of?.npz"))):
    q = np.load(f); k = tuple(os.path.basename(f).split("_")[1:5])
    if len(q["x"]) >= 10: D.setdefault(k, []).append(q)
for (ft, st, va, b), q in sorted(D.items()):
    x = np.concatenate([a["x"] for a in q]); sd = np.concatenate([a["sd"] for a in q]); t = float(q[0]["true"]); o = x - np.log(t)
    s = f"{ft:9s} {st:5s} {va} bin {b} planted {t:5.1f}: mean N back x{np.exp(o).mean():.3f}, median x{np.exp(np.median(o)):.3f}, mean ln {o.mean():+.3f} +- {o.std()/len(o)**.5:.3f}, scatter {o.std():.3f}, bootstrap error {sd.mean():.3f}, covers {np.mean(np.abs(o)<sd)*100:.0f} per cent ({len(x)} mocks)"; print(s); out.append(s)
open(os.path.join(CACHE, "b4_mocks.txt"), "w").write("\n".join(out) + "\n")
