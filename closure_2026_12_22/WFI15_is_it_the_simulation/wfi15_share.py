"""WFI15 step 6, POST HOC: which knob carries the word, what the simulation explains without its scatter, and the numbers for WFI19. python3 -W ignore -B wfi15_share.py
Writes wfi15_share.out and wfi15_ranges.json. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing; "cold" means cold dark energy, never a particle."""
from wfi15_fit import *
np.seterr(all="ignore"); SK = (("kids", "desi"), ("kids", "fresh"), ("new", "desi"), ("new", "fresh")); M4 = [Model(nm, n) for n, nm in SK]; X0 = [x0(M) for M in M4]
def gs(M, a, st): i = int(2 * a); w = 2 * a - i; return float(np.interp(st, (1 - w) * M.st[i] + w * M.st[min(i + 1, 2)], range(len(SG))))
def fit(fix, pen=None, base=None):
    r = []
    for M in M4: M.pen, M.fix, M.base = pen or PEN, fix(M) if callable(fix) else fix, None if base is None else [M.tri(t, *base(M)) for t in (M.dL, M.dP, M.dN)]; r.append(M.best() if len(M.fix) < 6 else (lambda x: (M.chi(x), x))(np.array([M.fix[i] for i in range(6)], float))); M.base = None
    return r
def tell(lab, r): P_(f"   {lab:62s} {' '.join(f'{q[0]:6.1f}' for q in r)} | chance {' '.join(f'{chi2.sf(q[0], 9):7.2g}' for q in r)} | share {f_([min(max((x - q[0]) / (x - 9), 0), 1) for x, q in zip(X0, r)])}"); return r
P_("POST HOC. UM as it comes " + f_(X0, 1) + " for 9 (KiDS + DESI, KiDS + fresh, DECADE + DESI, DECADE + fresh)"); NS_ = (PEN[0], (0, 0)) + PEN[2:]
P_("1. One knob held where UniverseMachine has it, the others free in their ranges"); tell("nothing held", fit({})); tell("scatter held at UM's 0.19", fit(lambda M: {1: gs(M, .5, .19)}, NS_)); tell("scatter held at the printed 0.17", fit(lambda M: {1: gs(M, .5, .17)}, NS_)); tell("no gas", fit({3: 0.})); tell("sigma_8 0.823", fit({4: .823})); tell("concentrations as they are", fit({5: 1.})); tell("alpha 0.5", fit({0: .5})); tell("all orphans kept", fit({2: 1.}))
P_("2. One knob free, the others where UM has them (star masses given anew, alpha 0.5, scatter 0.19, orphans kept, no gas)"); H = lambda M: {0: .5, 1: gs(M, .5, .19), 2: 1., 3: 0., 4: .823, 5: 1.}; Z = lambda *k: (lambda M: {i: v for i, v in H(M).items() if i not in k})
tell("nothing free", fit(Z(), NOP)); tell("scatter", fit(Z(1), ((0, 0),) + PEN[1:])); tell("gas", fit(Z(3), ((0, 0), (0, 0)) + PEN[2:])); tell("sigma_8", fit(Z(4), ((0, 0), (0, 0), (0, 0), (0, 0)) + PEN[4:])); tell("concentrations", fit(Z(5), NOP[:5] + PEN[5:])); tell("alpha", fit(Z(0), PEN[:1] + NOP[1:])); tell("orphans", fit(Z(2), NOP)); tell("scatter and gas", fit(Z(1, 3), ((0, 0),) + PEN[1:4] + NOP[:2]))
P_("3. Without the scatter, UM's own star masses as the start (changes of the grid added to UM): orphans, gas, sigma_8, concentrations, alpha free"); B = lambda M: (1., gs(M, .5, .19), 2.)
r = tell("scatter as UM's", fit(lambda M: {1: gs(M, .5, .19)}, NS_, B)); M = M4[0]; P_(f"      main pairing: alpha {r[0][1][0]:.2f} orphans {r[0][1][2]:.2f} gas {r[0][1][3]:.2f} sigma_8 {r[0][1][4]:.3f} conc {r[0][1][5]:.2f}")
r = tell("the same, gas alone at the middle of its range, nothing free", fit(lambda M: {0: .5, 1: gs(M, .5, .19), 2: 1., 3: .5, 4: .823, 5: 1.}, NOP, B)); r = tell("the same, gas 0.5, sigma_8 0.811, orphans free", fit(lambda M: {0: .5, 1: gs(M, .5, .19), 3: .5, 4: .811, 5: 1.}, NOP, B))
P_("4. What noise in the star masses does to the scatter measured here: UM's true star masses with a Gaussian error, matched again; scatter by class, and mean")
D = np.memmap(os.path.join(REPO, "_external_data", "universemachine_dr1_bolshoip", "sfr_catalog_0.842842.bin"), L.DT, "r"); Bx, g0 = catalogue("um", 1); g = np.load(os.path.join(OUT, "um.npz")); V = (Bx["BOX"] / .7) ** 3; sm = np.log10(np.maximum(g["sm"].astype(float), 1.)); p = np.log10(g["mp"]) / 6 + .5 * np.log10(np.maximum(g["vmp"], 1.)); rr = np.random.default_rng(5); T = []
for e in (0., .082, .12, .16, .20, .25, .30, .35):
    x = sm + e * rr.standard_normal(len(sm)); lm = remap7(x, scales(np.sort(x)[::-1], V)[0]); k = (lm > 9) & ~g["orph"]; b = np.floor(p / .02).astype(int); b = np.where(k, b - b[k].min(), -1); n = np.bincount(b[k]); m = np.bincount(b[k], lm[k]) / np.maximum(n, 1); v = np.sqrt(np.bincount(b[k], lm[k] ** 2) / np.maximum(n, 1) - m ** 2); s_ = [np.average(v[(m > lo) & (m < hi) & (n > 5)], weights=n[(m > lo) & (m < hi) & (n > 5)]) for lo, hi in zip(MC[:-1], MC[1:])]; T.append((e, np.mean(s_))); P_(f"   error {e:.3f}: scatter {f_(s_, 3)}, mean {np.mean(s_):.3f}")
T = np.array(T); P_("   so the fit's 0.23, 0.24, 0.25, 0.26 mean a star-mass error of " + " ".join(f"{np.interp(y, T[:, 1], T[:, 0]):.2f}" for y in (.23, .24, .25, .26)) + " dex on UM's true masses, of which UM itself has 0.08")
def eff(M, a, b): u, v = M.fc(a), M.fc(b); return [(np.asarray(v[i]) - np.asarray(u[i])).round(3).tolist() for i in range(3)]
O = {}
for M, nm in ((M4[0], "desi"), (M4[1], "fresh")):
    M.base = None; c = lambda a=.57, st=.19, q=1., g=0., s8=.823, k=1.: np.array([a, gs(M, a, st), q, g, s8, k]); t = lambda n, a, b, sc=False: dict(name=n, **dict(zip(("light", "speed", "number"), eff(M, a, b))), scatter=sc)
    O[nm] = dict(middle=[t("gas 0.5 for none", c(), c(g=.5)), t("sigma_8 0.811 for 0.823", c(), c(s8=.811))], one_error=[t("gas, 0.35", c(g=.15), c(g=.5)), t("sigma_8, 0.02", c(s8=.791), c(s8=.811)), t("concentrations, 0.10", c(k=.9), c()), t("alpha, 0.25", c(a=.32), c(a=.57)), t("orphans, 0.29 (flat 0 to 1); leave out where their share is free", c(q=.36), c(q=.65)), t("scatter, 0.05; leave out where star-mass error is in", c(st=.19), c(st=.24), True)])
    for k in ("middle", "one_error"):
        for q in O[nm][k]: P_(f"   {nm} {k:9s} {q['name']:66s} light {f_(q['light'])} pull {f_(q['speed'])} numbers {f_(q['number'])}")
P_("5. Ranges added up (middle of gas and sigma_8; errors in quadrature): factor on light | pull | numbers, light middle heavy")
for nm in O:
    m = [np.sum([q[k] for q in O[nm]["middle"]], 0) for k in ("light", "speed", "number")]
    for lab, sc in (("without scatter", False), ("with scatter", True)): e = [np.sqrt(np.sum([np.square(q[k]) for q in O[nm]["one_error"] if sc or not q["scatter"]], 0)) for k in ("light", "speed", "number")]; P_(f"   {nm} {lab}: " + " | ".join(f"{f_(np.exp(x))} (+- {f_(y)} in ln)" for x, y in zip(m, e)))
P_("6. How far from print? the printed upper error is 0.03, the frozen range took 0.05"); tell("scatter 0.17 +- 0.03", fit({}, (PEN[0], (.17, .03)) + PEN[2:])); tell("the same, no gas", fit({3: 0.}, (PEN[0], (.17, .03)) + PEN[2:]))
P_("7. Scatter held at what a star-mass error on UM's true masses gives (WFI14's inventory of DESI's error: about 0.12 to 0.16 from comparisons, 0.20 at its generous end)")
for e in (.12, .16, .20, .30): y = float(np.interp(e, T[:, 0], T[:, 1])); tell(f"error {e:.2f}, scatter {y:.3f}", fit(lambda M: {1: gs(M, .5, y)}, NS_))
json.dump(O, open(os.path.join(HERE, "wfi15_ranges.json"), "w"), indent=1); open(os.path.join(HERE, "wfi15_share.out"), "w").write("\n".join(LOG) + "\n")
