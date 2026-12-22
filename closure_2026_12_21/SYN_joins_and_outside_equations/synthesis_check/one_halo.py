# Is the counted halo of a galaxy the law's own pull counted a second time?  python3 -B one_halo.py [MUT]
# The law's total mass inside the radius where its own mean density is 200 critical, against NWT28's and NWT28R's counts of cold lumps. In the deep form it is M_200/M_b = a0/(10 H V).
import math, sys
G, MS, KPC = 6.674e-11, 1.989e30, 3.0857e19; H = 67.4e3 / 3.0857e22; mut = 'MUT' in sys.argv
LANE = {10.0: (30, 19, 48), 10.75: (29, 18, 48), 11.3: (36, 18, 74)}; REV = {10.0: 43, 10.5: 33, 11.0: 48}   # M_200/M_b, 1 sigma range; the reviewer gave no range here
bad = 0; far = 0
for foot, a0 in (('canonical', 9.3603e-11), ('alt', 1.1312e-10)):
    if mut: a0 /= 100
    for lg in sorted(set(LANE) | set(REV)):
        Mb = 10 ** lg * MS; V = (G * Mb * a0) ** .25; lo, hi = 1 * KPC, 5000 * KPC
        for _ in range(200):
            R = math.sqrt(lo * hi); gN = G * Mb / R ** 2; g = .5 * (gN + math.sqrt(gN * gN + 4 * a0 * gN))
            if g / R > 100 * H * H: lo = R
            else: hi = R
        m = g * R * R / G / Mb; s = ''
        if lg in LANE: c, a, b = LANE[lg]; s += f' lane {c} ({a} to {b})'; bad += not a <= m <= b
        if lg in REV: s += f' reviewer {REV[lg]}'; far += abs(math.log10(m / REV[lg])) > .35
        print(f'{foot:9s} lg M_b {lg:5.2f}: law {m:5.1f} M_b inside {R / KPC:4.0f} kpc (deep form {a0 / (10 * H * V):5.1f}) | counted{s}')
print('law outside the lane\'s 1 sigma range in', bad, 'of 6 cells; more than 0.35 dex from the reviewer in', far, 'of 6')
sys.exit(0 if bad == 0 and far == 0 else 1)
