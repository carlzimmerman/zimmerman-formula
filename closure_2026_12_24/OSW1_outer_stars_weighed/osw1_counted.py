"""OSW1 outside witnesses, no votes: outer stars that were counted or weighed by others, and the colours of our own images, against what the idea needs.
python3 -W ignore -B osw1_counted.py      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.environ.get("OSW1", HERE)); import osw1_size as Z; import numpy as np; OUT = []
UP = os.path.join(os.environ.get("OSW1", HERE), "..", ".."); NEED = (("RISE", .3), ("STEP2", .55), ("STEP3", 1.), ("LATE", .43))
def P(s=""): print(s, flush=True); OUT.append(s)
J = json.load(open(os.path.join(UP, "closure_2026_12_22", "APF1_apertif_fresh_outer_speeds", "apf1_light.json")))["fr"]; recipe = lambda gr: np.log10(.5) + J["c0"] - 2.86 + J["c1"] * (gr - .6)      # log mass per r light: half a sun per 3.6 micron light, r light from flux with the Sun at 4.65
P("1. The Milky Way at the Sun, stars counted, dead ones and brown dwarfs in (astro-ph/0608193): 35.5 suns and 24.4 suns of V light per square parsec, B-V about 0.58")
gr = 1.02 * .58 - .22; Lr = 24.4 * 10 ** (.4 * (.41 * gr - .01 - (4.81 - 4.65))); got = np.log10(35.5 / Lr) - recipe(gr); P(f"   g-r = {gr:.2f}; mass per r light {35.5 / Lr:.2f} counted, {10 ** recipe(gr):.2f} by our recipe: {got:+.2f} dex, error about 0.07 (0.2 of 1.5 in the counted ratio, colours by published lines)")
for R0 in (2.6, 3.2, 3.8): P(f"   needed there if the Sun sits at {R0} disc lengths: " + ", ".join(f"{t} {Z.excess(t, k, np.array([R0]))[0]:+.2f}" for t, k in NEED))
P("2. NGC 6946, weighed by the up-and-down motions of its stars (2010.03991, table 5): mass per 3.6 micron light"); x, y, e = np.array([.59, 1.07, 1.57, 2.63, 3.64]), np.array([.48, .72, .26, .29, .47]), np.array([.17, .24, .12, .12, .40])
for t, k in (("RISE", 0.),) + NEED: f = 10 ** Z.excess(t, k, x); a = (y * f / e ** 2).sum() / (f * f / e ** 2).sum(); P(f"   {t if k else 'the same everywhere':20s} k {k:.2f}: misfit {(((y - a * f) / e) ** 2).sum():.1f} on 4, at {a:.2f} in the middle")
P("   the weaker shapes left when the law's strength is free: needed at the Sun (3.2 lengths, counted +0.08 +- 0.07) and misfit on NGC 6946 (none 3.9)")
for t, k in (("RISE", .09), ("RISE", .14), ("RISE", .16), ("STEP2", .17), ("STEP2", .30), ("LATE", .30)): f = 10 ** Z.excess(t, k, x); a = (y * f / e ** 2).sum() / (f * f / e ** 2).sum(); P(f"   {t} k {k:.2f}: {Z.excess(t, k, np.array([3.2]))[0]:+.2f}; {(((y - a * f) / e) ** 2).sum():.1f}")
P("   whole star disc, plain exponential, step rounded as in osw1_size.py / sharp: STEP2 k 0.55 %.2f / %.2f, STEP3 k 1.0 %.2f / %.2f" % (1 + Z.table("STEP2", .55)[1], 1 + 3 * np.exp(-2.) * (10 ** .55 - 1), 1 + Z.table("STEP3", 1.)[1], 1 + 4 * np.exp(-3.) * 9))
P("3. Our own images (SWI2, 232 discs): colour less that at 1 to 1.5 disc lengths, middle disc"); L = np.load(os.path.join(UP, "closure_2026_12_23", "SWI2_star_discs_from_images", "swi2_light.npz")); ok = L["ok"]; I, c, mid, ce = L["I"][ok], L["col"][ok], L["mid"], L["ce"][ok]; k = (mid > .25) & (mid < .8)
h = np.array([-1 / np.polyfit(mid[k & (i > 0)], np.log(i[k & (i > 0)]), 1)[0] for i in I]); base = np.array([np.interp(1.25 * q, mid, v) for q, v in zip(h, c)])
for u in (2, 3, 4, 5, 6):
    v = np.array([np.interp(u * q, mid, w) if u * q < mid[min(int(n) - 1, 29)] else np.nan for q, w, n in zip(h, c, ce)]) - base; m = np.nanmedian(v); P(f"   {u} lengths: g-r {m:+.3f} ({np.isfinite(v).sum()} discs) = {J['c1'] * m:+.2f} dex of mass per light by the recipe; needed " + ", ".join(f"{t} {Z.excess(t, q, np.array([float(u)]))[0]:+.2f}" for t, q in NEED))
P("OSW1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(os.path.join(HERE, "osw1_counted.out"), "w").write("\n".join(OUT) + "\n")
