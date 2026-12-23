"""WFI5, for the page, sets no word: of the net companions UniverseMachine shows round isolated hosts, how many are true satellites of that host (its parent halo number), inside its halo radius in three dimensions, or orphans; and how many hosts are satellites themselves.
Information only; kappa = 1/2, 5.41 and L* are FITTED."""
import os
import numpy as np, wfi5_lib as L
OUT = []


def say(t): print(t, flush=True); OUT.append(t)


if __name__ == "__main__":
    W = L.cached("world", L.world); S = L.cached("um", L.um); h = S["host"]; f = lambda v: " ".join(f"{x:.2f}" for x in v)
    say("UniverseMachine, isolated hosts, share of the net companions (counted companions less far ring) by ring 30-60, 60-100, 100-150, 150-250, 250-500 kpc")
    for s in L.SM:
        lm, _ = L.remap(S["lm"], S["V"], L.number(W, s, 2720.)); o = L.simsample(S, lm, s, seed=0); ms = np.random.default_rng([5, 0]).random(len(lm)) < L.MEAS; N = np.zeros((3, 5, 6)); sat = np.zeros((3, 2))
        for x, p in zip(o, S["P"]):
            c = np.full(len(h), -1); c[x["u"]] = np.digitize(x["lm"], L.MB) - 1; rg = L.ringof(p["R"]); k = (c[p["I"]] >= 0) & ms[p["J"]] & (lm[p["J"]] >= L.LC[s]) & (rg >= 0); I, J, g, r3 = h[p["I"][k]], p["J"][k], rg[k], p["r3"][k]; cl = c[p["I"][k]]
            mine = S["up"][J] == S["id"][I]; kin = ~S["cen"][I] & ((S["up"][J] == S["up"][I]) | (S["id"][J] == S["up"][I])); inr = r3 < S["Rv"][I]
            for a, m in enumerate((np.ones(len(J), bool), mine, mine & inr, S["orph"][J] & mine, kin)): np.add.at(N[:, a], (cl[m], g[m]), 1.)
            for i in range(3): q = x["g"][c[x["u"]] == i]; sat[i] += (len(q), (~S["cen"][q]).sum())
        n = L.net(N)
        for i in range(3): say(f"{s:4s} {L.MB[i]:.1f}: true satellites {f(n[i, 1] / n[i, 0])}; of these inside the halo radius {f(n[i, 2] / n[i, 1])}; orphans among true satellites {f(n[i, 3] / n[i, 1])}; companions of a host that is itself a satellite {f(n[i, 4] / n[i, 0])}; hosts that are satellites {sat[i, 1] / sat[i, 0]:.3f}")
    say("information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED"); open(os.path.join(L.HERE, "wfi5_true.out"), "w").write("\n".join(OUT) + "\n")
