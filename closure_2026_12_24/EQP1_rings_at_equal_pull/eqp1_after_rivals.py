"""EQP1 after the word, no votes: is it GAS at the ring, or just being far out? And does it hold without a free level for each disc?
python3 -W ignore -B eqp1_after_rivals.py   Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; sys.argv = [sys.argv[0], "x"]
import eqp1 as Q; from eqp1 import *
from eqp1_after import redo, none
from eqp1_after_places import avg
from eqp1_after_local import moved, good
Q.OUT.clear(); sg = sig(); G = Q.U.A
def terms(D, a0, Ws, level=.5, err=True):
    """several plain terms at once (no gas share of the disc in them) on one free curve and the mass term; level = how freely each disc's own level may move"""
    Z = table(D, a0); mk = Z["mk"]; Y = design(Z)[..., 1:]; X = np.concatenate([(avg(D, a0, W) * mk)[..., None] for W in Ws] + [Y], -1) if Ws else Y; V = cov(Z, sg) - (.25 - level ** 2) * mk[:, :, None] * mk[:, None, :]
    if level < .5: X = np.concatenate([X, (1. * mk)[..., None], ((Z["m"][:, None] - 10.3) * mk)[..., None]], -1); D_ = D["ei"][good(D, a0)]; inc = np.radians(np.clip(D["inc"][good(D, a0)], 30, 85)); e = np.radians(D_) / np.tan(inc) / math.log(10); V = V + (e ** 2)[:, None, None] * mk[:, :, None] * mk[:, None, :]
    r = gls(Z, X, sg, np.linalg.inv(V)); return r, (redo(r, slice(0, len(Ws)), 300).std(0) if err and Ws else None)
def parts(D): i = D["id"].astype(int); b = np.maximum(D["st"] + D["gs"], 1.); return dict(gas=D["gs"] / b, last=D["r"] / D["last"][i], lengths=L10(D["r"] / D["Rd"][i]), kpc=L10(D["r"]), disc=(1 / (1 + 10 ** (D["ms"] - D["mg"])))[i])
if __name__ == "__main__":
    for F in ("canonical", "alt"):
        D = get(); a0 = A0[F]; W = parts(D); P(f"== {F}: plain terms, every disc with its own free level; misfit gained over none"); c0 = terms(D, a0, [])[0][4]
        for lab, k in (("gas's part of the ring's pull", ["gas"]), ("ring over last ring", ["last"]), ("log ring over disc length", ["lengths"]), ("log ring in kpc", ["kpc"]), ("gas's part and ring over last ring", ["gas", "last"]), ("gas's part and log ring over disc length", ["gas", "lengths"]), ("gas's part and log ring in kpc", ["gas", "kpc"])):
            r, e = terms(D, a0, [W[q] for q in k]); P(f"   {lab:44s} " + ", ".join(f"{q} {r[0][j]:+.3f} +- {e[j]:.3f}" for j, q in enumerate(k)) + f"; gained {c0 - r[4]:+.1f}")
        P("   without a free level (level within 0.06 dex and tilt error):")
        for lab, k in (("gas's part of the ring's pull", ["gas"]), ("gas's part at the ring, and of the whole disc", ["gas", "disc"])): r, e = terms(D, a0, [W[q] for q in k], level=.06); P(f"   {lab:44s} " + ", ".join(f"{q} {r[0][j]:+.3f} +- {e[j]:.3f}" for j, q in enumerate(k)))
        i = D["id"].astype(int); T = dict(r=D["r"], Ms=10 ** D["ms"][i], Mg=10 ** D["mg"][i], st=np.maximum(D["st"], 1.), gs=D["gs"]); mod = {"law on stars, gas pulls plainly": .5 * L10(np.maximum(A.P.law(np.maximum(D["st"], 1.), D["r"], a0) ** 2 + D["gs"], 1.)), "halo, moster": G.D.fore(T, "moster", a0), "halo, behroozi": G.D.fore(T, "behroozi", a0)}
        for lab, v in mod.items(): r, _ = terms(dict(D, V=10 ** v), a0, [W["gas"], W["disc"]], level=.06, err=False); r1, _ = terms(dict(D, V=10 ** v), a0, [W["gas"]], level=.06, err=False); P(f"     {lab:32s} says: gas alone {r1[0][0]:+.3f}; at the ring {r[0][0]:+.3f}, of the whole disc {r[0][1]:+.3f}")
    D = get(); a0 = A0["canonical"]; a = json.load(open(os.path.join(HERE, "eqp1_retune_1.json")))["a"]; rng = np.random.default_rng(78); o = []
    for _ in range(40): E = moved(D, fake(D, "NONE", rng, sg, a)); o.append([terms(E, a0, [parts(E)["gas"]], level=.06, err=False)[0][0][0], *terms(E, a0, [parts(E)["gas"], parts(E)["disc"]], level=.06, err=False)[0][0][:2]])
    o = np.array(o); P("40 made-up skies where the law holds, canonical, no free level: gas alone {:+.3f} +- {:.3f}; at the ring {:+.3f} +- {:.3f}, of the whole disc {:+.3f} +- {:.3f}".format(*[f(o[:, j]) for j in range(3) for f in (np.mean, np.std)]))
    P(END); open(os.path.join(HERE, "eqp1_after_rivals.out"), "w").write("\n".join(Q.OUT) + "\n")
