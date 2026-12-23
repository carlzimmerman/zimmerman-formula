"""LATE step 3b and 4: reads settle/*.npz. When, if ever, is the halo on the law (CLF6's line: eight radii within 0.10 dex, swing at most 0.10, over 1 Gyr or the time there is); how far the inner discs' speed is off today; how large the drop is. python3 -B late_table.py [turned] -> late_table[_MUTATE].out; turned = the control with the push turned into a pull: it must not pass, exit 1"""
# APF1: mean speed over the law, with its real spread as error (its page, point 4)
import glob, os, sys, numpy as np; HERE = os.path.dirname(os.path.abspath(__file__)); L = []; MUT = "turned" in sys.argv; on = tot = 0; ZS = (.5, .3, .2, .1, .05, .02); AP = dict(canonical=(-.029, .029 / 1.4), alt=(-.047, .047 / 2.0)); W = {}
hd = lambda M: 3.2 * (M / 1e10) ** .35
for f in sorted(glob.glob(HERE + "/settle/*.npz")):
    if ("turned" in f) != MUT: continue
    n = os.path.basename(f)[:-4]; M, foot, mu = n.split("_")[:3]; Z = np.load(f); r = Z["rad"]; k = (r <= 5 * hd(float(M))); L.append(f"== {n}: radii {np.round(r, 1).tolist()} kpc; disc radii used {int(k.sum())}")
    for z in ZS:
        t, D = Z[f"t_{z}"], Z[f"D_{z}"]; b = D[0]; D, t = D[1:], t[1:]; ok = [i for i in range(19, len(t)) if np.abs(D[i-19:i+1].mean(0)).max() <= .1 and np.ptp(D[i-19:i+1], 0).max() <= .1]; w = D[-20:]; now = D[-4:].mean(0); tot += 1; on += bool(ok); v = now[k].mean() / 2; a, e = AP[foot]; W.setdefault((foot, z), []).append((abs(v), v, n))
        L.append(f"  z_s {z:4}: {t[-1]:.2f} Gyr; on the law for 1 Gyr: {'from ' + format(t[ok[0]] - 1, '.1f') if ok else 'never'}; pull/law, dex, before {b[k].mean():+.2f} (disc) {b[-1]:+.2f} (edge), last 0.2 Gyr {now[k].mean():+.2f} {now[-1]:+.2f}; largest miss {np.abs(w.mean(0)).max():.2f}; disc speed over the law's {v:+.3f} dex, change {v - b[k].mean() / 2:+.3f}; APF1 measured {a:+.3f} +- {e:.3f}: {abs(v - a) / e:.1f} errors")
L.append(f"cells on the law for 1 Gyr at any time: {on} of {tot}")
for (foot, z), x in sorted(W.items(), key=lambda q: (q[0][0], -q[0][1])): m = min(x); a, e = AP[foot]; L.append(f"mildest cell {foot} z_s {z}: {m[2]}, disc speed {m[1]:+.3f} dex, {abs(m[1] - a) / e:.1f} errors from APF1")
print("\n".join(L)); open(f"{HERE}/late_table{'_MUTATE' if MUT else ''}.out", "w").write("\n".join(L) + "\n"); sys.exit(1 if MUT and on == 0 else 0)
