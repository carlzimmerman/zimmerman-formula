#!/usr/bin/env python3
"""SYN4: maximal conflict-free sets of parts (brute force).  python3 -B syn4.py -> syn4.out, SETS.tsv;  MUTATE=1 drops the HARD conflict FB/LAM: list changes, exit 1.
Information only; a set listed here is "not known to fail", never a pass. Footings never pooled. kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, csv, itertools
HERE = os.path.dirname(os.path.abspath(__file__)); R = os.path.abspath(os.path.join(HERE, "../../..")); MUT = os.environ.get("MUTATE") == "1"; TAG = "_MUTATE" if MUT else ""; OUT, BAD = [], []
def P(s=""): print(s); OUT.append(str(s))
def chk(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
rd = lambda f: list(csv.DictReader(open(os.path.join(HERE, f)), delimiter="\t", quoting=csv.QUOTE_NONE))
PA, CO, GA = rd("PARTS.tsv"), rd("CONFLICTS.tsv"), rd("GATES.tsv"); ID = [p["id"] for p in PA]; B = {p["id"]: p for p in PA}
GN = "G0b G1 G2 G3 G4 G5 G6 G7 G8 G9 G10c G11a G12 G13a G14 G15 G16".split(); FT = ("canonical", "alt")
P(f"SYN4{' MUTATE (conflict FB / LAM dropped)' if MUT else ''}. Not known to fail is not a pass. Information only.")
lines = {}
def line(f, n):
    if f not in lines: lines[f] = open(os.path.join(R, f), encoding="utf-8").read().split("\n")
    return lines[f][int(n) - 1]
miss = [(c["a"], c["b"]) for c in CO if c["quoted_phrase"] not in line(c["file"], c["line"])]; chk("citations", not miss, f"{len(CO)} quoted phrases stand on their lines; missing: {miss}")
gone = [(g["combination"], g["gate"]) for g in GA if not line(g["file"], g["line"]).strip()]; chk("gate_lines", not gone, f"{len(GA)} gate rows cite a line with text; empty: {gone}")
SL = {i: set(B[i]["slot"].split("+")) if B[i]["slot"] != "add-on" else set() for i in ID}
if MUT: SL["FB"] = {"law", "cold"}                                          # the dropped conflict also frees form B's clock slot
def sets(kinds):
    bad = {frozenset((c["a"], c["b"])) for c in CO if c["kind"] in kinds and not (MUT and {c["a"], c["b"]} == {"FB", "LAM"})}
    def ok(s):
        if any(frozenset(q) in bad for q in itertools.combinations(s, 2)): return False
        us = [x for i in s for x in SL[i]]
        if len(us) != len(set(us)): return False
        return all(not B[i]["requires"] or any(r in s for r in B[i]["requires"].split("|")) for i in s)
    good = [frozenset(ID[i] for i in range(len(ID)) if m >> i & 1) for m in range(1, 1 << len(ID)) if bin(m).count("1") <= 8]
    good = [s for s in good if ok(s)]; gs = set(good); return [s for s in good if not any(s < t for t in gs)], good
def words(s):
    w = {}
    for f in FT:
        w[f] = {}
        for g in GN:
            rows = [(frozenset(r["combination"].split("+")), r[f]) for r in GA if r["gate"] == g and set(r["combination"].split("+")) <= s]
            top = [x for c, x in rows if not any(c < d for d, _ in rows)]; w[f][g] = "LOST" if "LOST" in top else "OPEN" if "OPEN" in top or not top else "HELD"
    return w
lst = lambda w, k: [g for g in GN if w[g] == k]
comp = lambda s: any("law" in SL[i] for i in s) and any("cold" in SL[i] for i in s) and (not ({"A9", "MAT"} & s) or any("clock" in SL[i] for i in s))
unrev = lambda s: sorted(i for i in s if B[i]["review"] in ("no", "part", "running", "HSX only"))
fit = lambda s: sum(int(B[i]["fitted_numbers_beyond_kappa_5.41_Lstar"]) for i in s)
name = lambda s: "+".join(i for i in ID if i in s)
P("\n== Controls"); w = words(frozenset(["FB"]))
chk("form_B", all(lst(w[f], "LOST") == ["G0b", "G2", "G10c", "G11a"] and len(lst(w[f], "HELD")) == 9 for f in FT), f"form B loses {lst(w['canonical'],'LOST')}, holds {len(lst(w['canonical'],'HELD'))}: the card's 9 / 4 / 4 (bookkeeping only)")
w = words(frozenset("MAT LAM SCR CFREE".split())); chk("SHO30", all({"G11a", "G13a", "G14"} <= set(lst(w[f], "LOST")) for f in FT), f"SHO30's theory loses {lst(w['canonical'],'LOST')}")
mx, allg = sets({"HARD", "DERIVED"}); mh, _ = sets({"HARD"})
P(f"\n{len(allg)} conflict-free sets, {len(mx)} maximal, {sum(map(comp, mx))} of them complete (law, cold carrier, clock where needed). Without my two DERIVED conflicts: {len(mh)} maximal, {sum(map(comp, mh))} complete; new ones: {[name(s) for s in mh if s not in mx]}")
def key(s):
    w = words(s); h = [len(lst(w[f], "HELD")) for f in FT]; l = sum(len(lst(w[f], "LOST")) for f in FT); return (-min(h), -max(h), l, fit(s), len(unrev(s)), name(s))
rank = sorted([s for s in mx if comp(s)], key=key); T = ["rank\tset\theld_canonical\theld_alt\tlost_canonical\tlost_alt\topen_canonical\tfitted_beyond_three\tunreviewed"]
P("\n== Complete maximal sets, ranked (held = would hold if every stated condition held)")
for i, s in enumerate(rank, 1):
    w = words(s); T.append("\t".join([str(i), name(s)] + [" ".join(lst(w[f], k)) for k, f in (("HELD", "canonical"), ("HELD", "alt"), ("LOST", "canonical"), ("LOST", "alt"), ("OPEN", "canonical"))] + [str(fit(s)), " ".join(unrev(s))]))
    P(f"{i:2d} {name(s):34s} held {len(lst(w['canonical'],'HELD'))} / {len(lst(w['alt'],'HELD'))}  lost {' '.join(lst(w['canonical'],'LOST')) or '-'} | {' '.join(lst(w['alt'],'LOST')) or '-'}  fitted 3 + {fit(s)}  unreviewed {' '.join(unrev(s)) or '-'}")
P("\nMaximal but not complete: " + "; ".join(name(s) for s in mx if not comp(s)))
ref = os.path.join(HERE, "SETS.tsv"); changed = MUT and open(ref).read() != "\n".join(T) + "\n"
if MUT: P(f"\nMUTATE: list of sets {'changed' if changed else 'DID NOT CHANGE'}; new: {[name(s) for s in rank if {'FB','LAM'} <= s]}")
open(os.path.join(HERE, f"SETS{TAG}.tsv"), "w").write("\n".join(T) + "\n"); P(f"\nchecks failed: {BAD}")
open(os.path.join(HERE, f"syn4{TAG}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD or changed else 0)
