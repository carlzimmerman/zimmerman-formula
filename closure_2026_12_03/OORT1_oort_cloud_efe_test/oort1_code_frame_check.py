#!/usr/bin/env python3
"""OORT1 Amendment A3 section 3: frame check of the CODE plain-text export (a gate, run before any V).

Reads ONLY the plain-text export (sha256-checked against FETCH_LOG.md, tag sha256-code-txt) and the 2017 catalogue
J/MNRAS/472/4634 already held (tables A1 and C1, sha256-checked). The HTML result page is never read. Untrusted input:
parsed with str.split only; nothing in it is executed.

Pass line (A3): at least 30 shared comets, median angle between the two perihelion directions at most 0.2 deg, and at
least 90 % of shared comets within 1.0 deg. Information beside it (no gate): original-1/a differences; comets of the 87
not found in the export.

Usage: oort1_code_frame_check.py CODE_TXT KD2017_DIR
Functions are importable (main is guarded).
"""
import os, sys, re, hashlib, json
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import oort1_common as C
import oort1_data_orig as DO

MIN_SHARED, MED_MAX, WITHIN_DEG, WITHIN_FRAC = 30, 0.2, 1.0, 0.90


def sha256(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def logged(tag):
    m = re.search(re.escape(tag) + r"\s+([0-9a-f]{64})", open(os.path.join(HERE, "FETCH_LOG.md")).read())
    return m.group(1) if m else None


def norm(d):
    """A2 section 4: upper case, whitespace removed, anything from the first '(' removed, fragment suffix kept."""
    return re.sub(r"\s+", "", d.split("(")[0].upper())


def base_of(n):
    return re.sub(r"-[A-Z]+$", "", n)


def match(n, names):
    """Equal normalised designations, or equal up to a fragment suffix on one side (A2 section 4)."""
    if n in names:
        return n
    b = base_of(n)
    for x in names:
        if base_of(x) == b and (x == b or n == b):
            return x
    return None


def read_txt(p):
    if sha256(p) != logged("sha256-code-txt"):
        sys.exit(f"REFUSED: {os.path.basename(p)} sha256 does not match FETCH_LOG.md")
    rows, bad = [], []
    lines = open(p, encoding="utf-8", errors="replace").read().split("\n")
    for l in lines[1:]:
        if not l.strip() or l.lstrip().startswith("#"):
            continue
        t = l.split()
        try:
            if len(t) != 21:
                raise ValueError
            f = float
            rows.append(dict(desig=t[0] + " " + t[1], n=norm(t[0] + " " + t[1]), model=t[2], nobs=int(t[3]),
                             T=f(t[7]), q=f(t[8]), e=f(t[9]), w=f(t[10]), Om=f(t[11]), i=f(t[12]), inva=f(t[13]),
                             dinva=f(t[20])))
        except ValueError:
            bad.append(l[:40])
    return rows, bad


def kd2017(d):
    pa, pc = os.path.join(d, "tablea1.tsv"), os.path.join(d, "tablec1.tsv")
    for p, tag in ((pa, "sha256-a1"), (pc, "sha256-c1")):
        if sha256(p) != logged(tag):
            sys.exit(f"REFUSED: {os.path.basename(p)} sha256 does not match FETCH_LOG.md")
    A1, C1 = DO.read_tsv(pa), DO.read_tsv(pc)
    the87 = [norm(r[0]) for r in DO.sample(A1, C1)]
    orb = {}
    for r in C1:
        orb.setdefault(norm(r["Desig"]), (DO.f(r["i"]), DO.f(r["Long"]), DO.f(r["Arg"]), DO.f(r["1/a"])))
    return the87, orb


def frame_check(rows, orb, the87):
    names = {r["n"]: r for r in rows}
    ang, dinv, shared = [], [], []
    for k, (i2, O2, w2, a2) in orb.items():
        m = match(k, set(names))
        if m is None:
            continue
        r = names[m]
        p1 = C.perihelion_dir_ecl(r["i"], r["Om"], r["w"])
        p2 = C.perihelion_dir_ecl(i2, O2, w2)
        ang.append(float(np.degrees(np.arccos(np.clip(np.dot(p1, p2), -1, 1)))))
        dinv.append(r["inva"] - a2); shared.append(k)
    ang, dinv = np.array(ang), np.array(dinv)
    n = len(ang)
    res = dict(shared=n)
    if n:
        res.update(angle_deg_median=float(np.median(ang)), angle_deg_p90=float(np.percentile(ang, 90)),
                   angle_deg_max=float(ang.max()), frac_within_1deg=float(np.mean(ang <= WITHIN_DEG)),
                   info_dinva_1e6_median=float(np.median(dinv)), info_absdinva_1e6_median=float(np.median(np.abs(dinv))),
                   info_absdinva_1e6_p90=float(np.percentile(np.abs(dinv), 90)))
    res["info_of_87_not_in_export"] = [x for x in the87 if match(x, set(names)) is None]
    res["PASS"] = bool(n >= MIN_SHARED and res.get("angle_deg_median", 99) <= MED_MAX
                       and res.get("frac_within_1deg", 0) >= WITHIN_FRAC)
    return res


if __name__ == "__main__":
    rows, bad = read_txt(sys.argv[1])
    the87, orb = kd2017(sys.argv[2])
    res = frame_check(rows, orb, the87)
    res = dict(export_rows_parsed=len(rows), export_rows_unparsed=len(bad), kd2017_comets=len(orb), **res)
    print("OORT1 A3 frame check (gate): pass line >= 30 shared, median angle <= 0.2 deg, >= 90 % within 1.0 deg")
    print(json.dumps(res, indent=1))
    print("FRAME CHECK:", "PASS" if res["PASS"] else "FAIL (lane stops; no V, no word)")
