"""CUB1: is there a principle that selects the cube of side l? (criteria CRITERIA.md, frozen 519ec188b3)

Part A: principles P1-P7 graded by S1 uniqueness, S3 compatibility, S4 independence.
Part B: given a uniform cube of side l = c/sqrt(G rho), readings B1-B6 of kappa = a/(G rho l).
MUTATE=1 runs twins TW1-TW3 and exits 1 when all bite (chain6 convention).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
"""
import json, math, os, sys
from scipy import integrate

HERE = os.path.dirname(os.path.abspath(__file__))
MUT = os.environ.get("MUTATE") == "1"
MEAS = {"canonical": (0.417, 0.095), "alt": (0.345, 0.078)}   # CFG493
OM, OR_, ODE, ZREC = 0.315, 9.1e-5, 0.685, 1090.0
RI_BOUND = 0.92          # Planck 2013 XXVI / 2015 XVIII, cubic T3, inscribed radius / chi_rec (provisional look-up)
AS1 = math.asinh(1.0)


# ---------- Part A ----------
def platonic(cube_deg=90.0):
    ang = {"tetrahedron": math.degrees(math.acos(1 / 3)), "cube": cube_deg,
           "octahedron": math.degrees(math.acos(-1 / 3)), "dodecahedron": math.degrees(math.acos(-1 / math.sqrt(5))),
           "icosahedron": math.degrees(math.acos(-math.sqrt(5) / 3))}
    tilers = [k for k, a in ang.items() if abs(360 / a - round(360 / a)) < 1e-9]
    return ang, tilers


def areas():
    return {"sphere (not space-filling)": (36 * math.pi) ** (1 / 3), "Weaire-Phelan (cited)": 5.288,
            "truncated octahedron (Kelvin)": (6 + 12 * math.sqrt(3)) / (8 * math.sqrt(2)) ** (2 / 3),
            "cube": 6.0}


def chi_rec():
    E = lambda z: math.sqrt(OM * (1 + z) ** 3 + OR_ * (1 + z) ** 4 + (1 - OM - OR_))
    return integrate.quad(lambda z: 1 / E(z), 0, ZREC, limit=500)[0]          # units c/H0


def l_over_hubble():
    return 1 / math.sqrt(3 * ODE / (8 * math.pi))                              # l = c/sqrt(G rho_DE) in c/H0


def part_a(require_isotropy=True, cube_deg=90.0):
    ang, tilers = platonic(cube_deg)
    A = {k: v for k, v in areas().items() if v is not None}
    min_tiler = min((v, k) for k, v in A.items() if "sphere" not in k)
    chi, l = chi_rec(), l_over_hubble()
    ri = (l / 2) / chi
    P = {
        "P1 dimensional naturalness": dict(S1=False, S1why="coefficient free (4pi/3 equally natural)", S3=True, S4=False,
                                           S4why="premise A restated"),
        "P2 coordinate cell": dict(S1=False, S1why="chart-dependent (spherical chart gives shells)", S3=True, S4=False,
                                   S4why="a chart is not physics"),
        "P3 regular space-filling": dict(S1=(tilers == ["cube"]), S1why=f"regular tilers {tilers}",
                                         S3=not require_isotropy, S3why="fixes preferred axes: anisotropic a0 sector",
                                         S4=True),
        "P4 minimal-area partition": dict(S1=(min_tiler[1] == "cube"), S1why=f"minimiser {min_tiler[1]} {min_tiler[0]:.3f}"
                                          f" < cube 6", S3=True, S4=True),
        "P5 cubic flat 3-torus side l": dict(S1=False, S1why="6 orientable flat manifolds; any parallelepiped domain",
                                             S3=ri > RI_BOUND,
                                             S3why=f"R_i/chi_rec = {ri:.3f} < {RI_BOUND} (excluded); comoving vs fixed l",
                                             S4=True),
        "P6 sup-norm metric": dict(S1=True, S1why="its unit ball is the cube", S3=not require_isotropy,
                                   S3why="not rotation invariant (breaks local Lorentz/isotropy)", S4=True),
        "P7 binary cube / orbifold 8": dict(S1=True, S1why="{0,1}^3", S3=True, S4=False, S4why="numerology (K389)"),
    }
    passing = [k for k, v in P.items() if v["S1"] and v["S3"] and v["S4"]]
    word = "CUBE SELECTED" if passing else "NO PRINCIPLE SELECTS THE CUBE"
    return dict(angles=ang, tilers=tilers, areas=A, chi_rec=chi, l=l, ri=ri, P=P, passing=passing, word=word)


# ---------- Part B (units G rho = 1, l = 1) ----------
def gz_column(xr, yr, d1, d2):
    """z-field at the origin from the box x in xr, y in yr, depth from d1 to d2 below (G rho = 1)."""
    f = lambda y, x: 1 / math.sqrt(x * x + y * y + d1 * d1) - 1 / math.sqrt(x * x + y * y + d2 * d2)
    return integrate.dblquad(f, xr[0], xr[1], yr[0], yr[1], epsabs=1e-12, epsrel=1e-10)[0]


def gz_far(xr, yr, d2):
    f = lambda y, x: 1 / math.sqrt(x * x + y * y + d2 * d2)
    return integrate.dblquad(f, xr[0], xr[1], yr[0], yr[1], epsabs=1e-12, epsrel=1e-10)[0]


def part_b(plant=False):
    B = {}
    B["B1 premise A literal c^2/(2l)"] = (0.5, False)
    B["B2 point mass at distance l"] = (1.0, True)
    face = 8 * 0.5 * AS1 - gz_far((-0.5, 0.5), (-0.5, 0.5), 1.0)              # 1/s term in closed form
    B["B3 cube field, face centre"] = (face, True)
    corner_z = 2 * 1.0 * AS1 - gz_far((0, 1), (0, 1), 1.0)
    B["B4 cube field, corner"] = (math.sqrt(3) * corner_z, True)
    B["B5 cube field, distance l on normal"] = (gz_column((-0.5, 0.5), (-0.5, 0.5), 0.5, 1.5), True)
    for a, lab in ((2.0, "2 (contains horizon)"), (2 / math.sqrt(3), "2/sqrt3 (inside horizon)"), (1.0, "1")):
        B[f"B6 horizon, side = {lab} r_s"] = (math.sqrt(a ** 3 / 2), True)
    if plant:
        B["TW2 planted c^2/(2l), flagged physical"] = (0.5, True)
    halves = [k for k, (v, phys) in B.items() if phys and abs(v - 0.5) < 1e-6]
    word = "CUBE GIVES 1/2 PHYSICALLY" if halves else "ONLY THE LITERAL FORMULA GIVES 1/2"
    return B, halves, word


def inwin(x, foot):
    mu, s = MEAS[foot]
    return mu - 2 * s <= x <= mu + 2 * s


def main():
    out = []
    P = out.append
    A = part_a()
    P("CUB1 Part A: principles that could select a cube")
    P("  Platonic dihedral angles: " + ", ".join(f"{k} {v:.2f}" for k, v in A["angles"].items())
      + f" -> regular space-fillers {A['tilers']}")
    P("  unit-volume cell areas: " + ", ".join(f"{k} {v:.3f}" for k, v in A["areas"].items()))
    P(f"  chi_rec = {A['chi_rec']:.4f} c/H0; l = c/sqrt(G rho_DE) = {A['l']:.4f} c/H0; cubic T3 of side l: "
      f"R_i/chi_rec = {A['ri']:.4f} (bound > {RI_BOUND})")
    for k, v in A["P"].items():
        P(f"  {k:32} S1 {'pass' if v['S1'] else 'FAIL'} ({v.get('S1why', '')}); S3 {'pass' if v['S3'] else 'FAIL'}"
          f"{' (' + v['S3why'] + ')' if not v['S3'] else ''}; S4 {'pass' if v['S4'] else 'FAIL'}"
          f"{' (' + v.get('S4why', '') + ')' if not v['S4'] else ''}")
    P(f"  PART A WORD: {A['word']}")

    B, halves, wb = part_b()
    P("\nCUB1 Part B: given a uniform cube of side l, kappa = a/(G rho l)")
    for k, (v, phys) in B.items():
        P(f"  {k:40} kappa = {v:.6f}  can2s {'in' if inwin(v, 'canonical') else '-'}  alt2s "
          f"{'in' if inwin(v, 'alt') else '-'}{'' if phys else '  (the premise itself)'}")
    P(f"  physical readings equal to 1/2: {halves}")
    P(f"  PART B WORD: {wb}")

    ka = {}
    ka["KA1"] = abs(A["angles"]["cube"] - 90) < 1e-12 and abs(A["angles"]["tetrahedron"] - 70.5288) < 1e-3
    ka["KA2"] = (abs(A["areas"]["cube"] - 6) < 1e-12 and abs(A["areas"]["truncated octahedron (Kelvin)"] - 5.315) < 1e-3
                 and abs(A["areas"]["sphere (not space-filling)"] - 4.836) < 1e-3)
    ka["KA3"] = 3.0 < A["chi_rec"] < 3.3
    far = gz_column((-0.5, 0.5), (-0.5, 0.5), 99.5, 100.5)
    ka["KA4"] = abs(far / (1 / 100 ** 2) - 1) < 1e-4
    ka["KA5"] = B["B1 premise A literal c^2/(2l)"][0] == 0.5
    P("\nKnown answers: " + ", ".join(f"{k} {'PASS' if v else 'FAIL'}" for k, v in ka.items()))
    res = dict(partA={k: v for k, v in A.items() if k != "P"}, principles=A["P"], wordA=A["word"],
               partB={k: v[0] for k, v in B.items()}, halves=halves, wordB=wb, known_answers=ka)
    if not all(ka.values()):
        res["wordA"] = res["wordB"] = "NOT EVALUABLE"
        P("NOT EVALUABLE")

    code = 0
    if MUT:
        P("\n=== MUTATE twins ===")
        a1 = part_a(require_isotropy=False)
        tw1 = a1["word"] != A["word"]
        P(f"TW1 (drop isotropy): {a1['word']} via {a1['passing']} -> {'BITES' if tw1 else 'NO BITE'}")
        _, h2, w2 = part_b(plant=True)
        tw2 = w2 != wb
        P(f"TW2 (planted physical c^2/2l): {w2} -> {'BITES' if tw2 else 'NO BITE'}")
        _, t3 = platonic(91.0)
        tw3 = t3 == []
        P(f"TW3 (cube dihedral 91 deg): regular tilers {t3} -> {'BITES' if tw3 else 'NO BITE'}")
        res.update(TW1=tw1, TW2=tw2, TW3=tw3)
        if tw1 and tw2 and tw3:
            code = 1
            P("All twins bite: exit 1 (chain6 convention).")
        else:
            P("A twin did not bite: lane VOID.")
    txt = "\n".join(out)
    print(txt)
    sfx = "_MUTATE" if MUT else ""
    open(os.path.join(HERE, f"cub1{sfx}.out"), "w").write(txt + "\n")
    json.dump(res, open(os.path.join(HERE, f"cub1{sfx}.json"), "w"), indent=1, default=str)
    sys.exit(code)


if __name__ == "__main__":
    main()
