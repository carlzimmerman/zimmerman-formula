#!/usr/bin/env python3
"""WBM15: the row "neighbour within 5 arcsec" as the rules word it (left out of wbm15_count.py by mistake): the pair's own partner is the neighbour; two-peaked or blended visits out too.   python3 -B wbm15_angle.py"""
from wbm15_count import *
D = W.level(F, F["bin"], F["used"])["D1"][A2].max(1); ang = z("sep_kAU") * 1e3 / z("d_pc"); two = (np.add.reduceat((G["two"] | G["blend"]).astype(float), G["off"][:-1]))[A2]; J = json.load(open(os.path.join(HERE, "wbm15_count.json"))); fits = {k: dict(v, near=[("_L" + v["cut"], v["share"])]) for k, v in J["A"]["fits"].items()}
for lab, u in (("partner beyond 5 arcsec, no two-peaked or blended visit", (ang > 5) & (two == 0).all(1)), ("partner beyond 5 arcsec", ang > 5), ("partner beyond 10 arcsec", ang > 10)):
    q, _, _ = rate(VREAL, D > LINE, use=u); h, e, _, fo, _ = carry(q, fits, q["n"], use=u); print("%-56s fast %3d: %.3f, twins %.3f, E = %.3f +- %.3f; H = %.2f +- %.2f  %s" % (lab, q["n"], q["fast"], q["twins"], q["E"], q["err"], h, e, " / ".join(words(q, q, h, e, fo))))
