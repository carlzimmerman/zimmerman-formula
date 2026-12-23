"""WFI15 step 4: are UniverseMachine's orphans too many, or wrongly placed in distance and speed? No word. python3 -W ignore -B wfi15_orphans.py
kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing; "cold" means cold dark energy, never a particle."""
from wfi15_fit import *

def main():
    B, g = catalogue("um", 1); o = OPT["desi"]; den = grid("desi", o); u = load("um"); AS, H = B["A"], B["H"]
    # 1. distance and speed inside halos, in 3 dimensions
    k = np.flatnonzero((g["up"] >= 0) & (g["x"] > 9.8)); h = g["up"][k]; d = g["P"][k] - g["P"][h]; d -= 250 * np.round(d / 250); r = np.sqrt((d ** 2).sum(1)) * 1e3 / g["r"][h]; v = g["V"][k] - g["V"][h] + 100 * np.sqrt(B["OM"] / AS ** 3 + 1 - B["OM"]) * AS * d; vv = np.sqrt(4.30091e-6 * g["m"][h] / H / (g["r"][h] * AS / H)); s = np.sqrt((v ** 2).sum(1) / 3) / vv; or_ = g["orph"][k]; lM = np.log10(g["m"][h] / .7); RB = np.array([0, .15, .3, .5, .75, 1.]); rat = np.ones((3, 5)); MB = (12., 12.7, 13.2, 14.)
    P_("satellites above simulated log star mass 9.8 in halos of three masses, by distance over halo radius (0 to .15, .15 to .3, .3 to .5, .5 to .75, .75 to 1): number of orphans / others | speed of one direction over the halo's circular speed, orphans / others")
    for i in range(3):
        a, b = [], []
        for j in range(5): q = (lM > MB[i]) & (lM < MB[i + 1]) & (r > RB[j]) & (r < RB[j + 1]); rm = lambda w: np.sqrt((s[w] ** 2).mean()); a.append(f"{(q & or_).sum()}/{(q & ~or_).sum()}"); x, y = rm(q & or_), rm(q & ~or_); b.append(f"{x:.2f}/{y:.2f}"); rat[i, j] = y / x
        P_(f"   log M {MB[i]} to {MB[i + 1]}: " + " ".join(a) + " | " + " ".join(b))
    # 2. what the pull becomes if orphans are given the others' speeds at the same distance, and which share of pairs they are
    Y = {k_: np.zeros((2, 9)) for k_ in ("as is", "orphans as fast as the others", "none")}; fr = np.zeros((2, 9))
    for dr in (1, 2):
        TT = pairs(B, g, den, o, dr); rg = np.random.default_rng(1000 + dr)
        for si, s_ in enumerate(SM):
            H3 = {k_: np.zeros((3, nb)) for k_ in Y}; no, nt = np.zeros(3), np.zeros(3)
            for T in TT:
                P = prep(T, s_, o, F.see(T, s_, o, rg)); q = P["k"]; oj = g["orph"][T["J"][q]] & T["same"][q]; hh = T["I"][q]; x = T["r3"][q] / T["Rv"][hh]; f = rat[np.clip(np.searchsorted(MB, np.log10(T["Mv"][hh] * H / .7)) - 1, 0, 2), np.clip(np.searchsorted(RB, x) - 1, 0, 4)]; c = P["ib"][hh]; H3["as is"] += np.bincount(c * nb + P["b"], minlength=3 * nb).reshape(3, nb); dv = np.where(oj, T["vh"][q] + T["vr"][q] * f + T["ver"][q], T["dv"][q]); w = np.abs(dv) < 1500; H3["orphans as fast as the others"] += np.bincount(c[w] * nb + F.vb(dv[w]), minlength=3 * nb).reshape(3, nb); w = ~g["orph"][T["J"][q]]; H3["none"] += np.bincount(c[w] * nb + P["b"][w], minlength=3 * nb).reshape(3, nb); no += np.bincount(c[~w], minlength=3); nt += np.bincount(c, minlength=3)
            for k_ in Y: Y[k_][dr - 1, 3 * si:3 * si + 3] = [fit_(t, 1500) for t in H3[k_]]
            fr[dr - 1, 3 * si:3 * si + 3] = no / nt
    m = lambda k_: np.exp(2 * (Y[k_] - Y["as is"]).mean(0)).reshape(3, 3).mean(0); P_(f"share of all pairs at 30 to 300 kpc that are orphans, light middle heavy: {f_(fr.mean(0).reshape(3, 3).mean(0))}; pull if orphans were as fast as other satellites at their distance: {f_(m('orphans as fast as the others'))} of the box's; without orphans {f_(m('none'))}")
    # 3. numbers by ring, DESI over the box
    T, _ = F.skypairs("desi", o); S = np.zeros((4, 9)); E = np.zeros((4, 9))
    for si, s_ in enumerate(SM):
        P = F.prep(T, s_, o); P["wide"] = np.ones(len(T["I"]), bool); P["lim"] = (T["lmj"] > F.LC[s_]) & (T["lmj"] <= T["lm"][T["I"]] - o["iso"]) & (np.abs(T["dv"]) < o["W"]); ok = P["ok"]; c = P["blk"][ok] * 3 + P["ib"][ok]; n = np.bincount(c, minlength=120).reshape(40, 3)
        for ri, rr in enumerate(RINGS): x = np.bincount(c, company(T, P, o, s_, rr)[ok], 120).reshape(40, 3); S[ri, 3 * si:3 * si + 3] = x.sum(0) / n.sum(0); E[ri, 3 * si:3 * si + 3] = np.sqrt(jv(np.log(np.maximum((x.sum(0) - x) / (n.sum(0) - n), 1e-3))))
    P_("net companions, DESI over the box by ring (30-100, 100-200, 200-350, 350-500 kpc), mean of the three shells; DESI's fibre losses are not put back, they matter in the first ring")
    for i in range(3):
        q = [i, i + 3, i + 6]; al, no_ = u["desi_NR"][:, q], u["desi_NR"][:, q] - u["desi_NO"][:, q]; y = S[:, q]; sh = (y - no_) / (al - no_); P_(f"   {NAMES[i]}: orphans kept {f_(np.exp(np.log(y / al).mean(1)))}, dropped {f_(np.exp(np.log(y / no_).mean(1)))} (+- {f_(np.sqrt((E[:, q] ** 2).sum(1)) / 3)}); share of orphans the sky wants {f_((y - no_).sum(1) / (al - no_).sum(1))}; share of the box's that are orphans {f_(1 - (no_ / al).mean(1))}")
    P_("   WFI5's ring counts with fibre losses put back (30-60, 60-100, 100-150, 150-250, 250-500 kpc), share of orphans wanted: below 11.2 0.32 0.55 0.75 0.92 1.5; above 11.2 0.26 0.24 0.18 0.17 -0.43")
if __name__ == "__main__":
    np.seterr(all="ignore"); from wfi15_box import _fit as fit_; main(); open(os.path.join(HERE, "wfi15_orphans.out"), "w").write("\n".join(LOG) + "\n")
