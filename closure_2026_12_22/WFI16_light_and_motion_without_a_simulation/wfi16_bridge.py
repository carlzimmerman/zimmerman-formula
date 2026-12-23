"""WFI16, post hoc: from this lane's speeds to RBS1's, one choice at a time (hosts of log star mass 10.9 to 11.3, speeds only): who is lone, which companions, how they are counted, how a spread of masses is read; and the star masses the law then needs. The same on the box, where the answer to "how heavy" is known. python3 -W ignore -B wfi16_bridge.py -> wfi16_bridge.out
kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing; "cold" means cold dark energy, never a particle."""
from wfi16_after import *; import wfi16_lib as X, wfi16_checks as CK
NS = np.exp(np.linspace(np.log(.3), np.log(40), 50)); LL_ = B4.L
def read(V, k, once, comp, npair=None):
    """one bell of one width per ring (no spread of masses) and with a spread of 0.35 dex, mean over 30 to 300 kpc; star masses for the law, Jeans equation, no spread, bent and power-law number profile, canonical and alt"""
    u = np.zeros(V["n"], bool); u[k] = True; u = u[V["I"]]; w = np.ones(len(V["I"])); w = w / np.maximum(V["num"][V["I"]], 1) if once else w; V = dict(V, W=np.ones(V["n"])); a = [speeds(V, k, s, comp, npair, once) for s in (0., .35)]; m = [np.exp(np.average(np.log(x[:, 0]), weights=x[:, 1] ** -2)) for x in a]; o = []
    iu = u & (V["R"] < 300); H = np.zeros((1, NV, NBV)); np.add.at(H[0], (np.digitize(V["R"][iu], RV) - 1, np.clip(np.digitize(V["v"][iu], VE) - 1, 0, NBV - 1)), w[iu]); H *= (npair or w[iu].sum() ** 2 / (w[iu] ** 2).sum()) / H.sum(); ms = 10 ** np.average(V["lm"][V["I"][iu]], weights=w[iu]); U = np.diff(VE) / 1500
    for kind in ("bend", "power"):
        nu, _ = numberprofile(V["R"][u], V["v"][u], (w / (V["cp"] if comp else 1.))[u], kind)
        for ft in (LL_.FT if kind == "bend" else LL_.FT[:1]): L = np.array([sum(bestfloor(H[:, r], cdfs(ringmean(nu, LL_.A.lawmass(RG, N * ms, LL_.A.A0K[ft]), 0., V["R"][iu], w[iu])[r:r + 1], 1500, 15., np.ones(1), np.ones(1)), U)[0][0, 0] for r in range(NV)) for N in NS]); j = int(np.clip(L.argmax(), 1, len(NS) - 2)); q = L[j - 1:j + 2]; o.append(np.exp(np.log(NS[j]) + np.log(NS[1] / NS[0]) * .5 * (q[0] - q[2]) / (q[0] - 2 * q[1] + q[2])))
    return m, o
def show(lab, V, k, comp, npair=None):
    n = V["num"][k]; b = V["b"][k]
    for once in (False, True): m, o = read(V, k, once, comp, npair); say(f"{lab}; {'every host once' if once else 'every companion once'}: one bell {m[0]:.0f} km/s, with a spread of masses {m[1]:.0f}; star masses for the law: canonical {o[0]:.1f}, alt {o[1]:.1f}, with a power-law number profile {o[2]:.1f}" + ("" if once else f" [{len(k):,} hosts, {n.sum():.0f} companions, net {(n - b).mean():.2f} a host]"))
if __name__ == "__main__":
    B, va, vp, NP_, w_ = load(); W = np.ones(90); base = X.SHELL
    for iso in (.15, .5):
        X.SKY["iso"] = X.BOX["iso"] = iso; T, _ = B4.skypairs("desi", X.SKY); A = company(gather(T, X.SKY)); red = T["red"][A["h"]]; A["cp"] = complete(A["R"], red[A["I"]]); m = (A["lm"] > 10.9) & (A["lm"] < 11.3); show(f"sky, lone and companions by {iso} dex, redshift 0.05 to 0.20, this lane's limits, all", A, np.flatnonzero(m), True); show("   red", A, np.flatnonzero(m & red), True)
        Q = B if iso == .15 else boxdata(1, W); m = (Q["lm"] > 10.9) & (Q["lm"] < 11.3); show(f"box, the same, all; true mean halo {np.log10(np.mean(Q['M'][m])):.2f}, of hosts of companions {np.log10(np.average(Q['M'][m], weights=np.maximum(Q['num'] - Q['b'], 0)[m])):.2f}", Q, np.flatnonzero(m), False, 5000)
    deep = (dict(near=(.02, .16), mid=(.16, .1601), far=(.1601, .1602)), dict(near=8., mid=8., far=8.)); X.SKY["shells"] = deep; T, _ = B4.skypairs("desi", X.SKY); A = company(gather(T, X.SKY)); red = T["red"][A["h"]]; A["cp"] = complete(A["R"], red[A["I"]]); m = (A["lm"] > 10.9) & (A["lm"] < 11.3); show("sky, by 0.5 dex, redshift 0.02 to 0.16, every measured companion (RBS1's sample but for magnitudes), all", A, np.flatnonzero(m), True); show("   red", A, np.flatnonzero(m & red), True); show("   blue", A, np.flatnonzero(m & ~red), True)
    open(os.path.join(ME, "wfi16_bridge.out"), "w").write("\n".join(CK.OUT) + "\n")
