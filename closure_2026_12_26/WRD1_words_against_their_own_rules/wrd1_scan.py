"""WRD1, the scan by program: lanes with a rules page that the four readers did not read (wrd1_lanes_read.txt), whose stored output prints a failed check, whose rules page gives a failed check a consequence.
Prints which of them never speak of a failed check on a result page; those were then read by hand. Reads only. python3 -B wrd1_scan.py -> wrd1_scan.out
It can only find a miss that an output calls a miss. Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 are FITTED."""
import glob, os, re
ME = os.path.dirname(os.path.abspath(__file__)); R = os.path.dirname(os.path.dirname(ME)); OUT = []
def say(s): print(s); OUT.append(s)
seen = set(open(os.path.join(ME, "wrd1_lanes_read.txt"), encoding="utf-8").read().split()); txt = lambda ps: "\n".join(open(p, encoding="utf-8", errors="replace").read() for p in ps)
rules = lambda d: glob.glob(d + "FROZEN*.md") + glob.glob(d + "PLAN*.md")
bad = re.compile(r"\b(FAIL|FAILED|FAILS|MISS|MISSED|NOT MET|NOT PASSED|BAD)\b"); chk = re.compile(r"known answer|\bKA\d?|\bcheck\b|control|planted|\btest\b|\b\([a-h]\)", re.I); no = re.compile(r"0 (FAIL|MISS)|FAIL(S|ED)?:? 0\b|no (FAIL|MISS)|must fail|as it must", re.I)
W = r"(NOT EVALUABLE|CANNOT TELL|NO WORD)"; C = r"(known answer|check|control|sabotage)"; cons = re.compile(rf"{W}[^\n]{{0,160}}{C}|{C}[^\n]{{0,160}}{W}", re.I)
told = re.compile(r"by the (strict |strictest )?letter|fail(s|ed)? (its|the|one|a|by)|known answer[^\n]{0,80}(fail|miss)|(fail|miss)[^\n]{0,80}(known answer|check|control)|check[^\n]{0,60}(fail|miss)|control[^\n]{0,60}(fail|miss)|not met|NOT EVALUABLE", re.I)
lanes = [d for d in sorted(glob.glob(os.path.join(R, "closure_2026_1[12]_*", "*", ""))) if rules(d) and os.path.relpath(d, R) not in seen and os.path.basename(d.rstrip("/")) != os.path.basename(ME)]; found = []
for d in lanes:
    if not cons.search(txt(rules(d) + glob.glob(d + "A*MENDMENT*.md"))): continue
    hits = [(os.path.basename(p), l.strip()[:150]) for p in sorted(glob.glob(d + "*.out")) if not re.search(r"mutate|sabot|_first|trial", os.path.basename(p), re.I) and os.path.getsize(p) < 3_000_000 for l in open(p, encoding="utf-8", errors="replace") if bad.search(l) and chk.search(l) and not no.search(l)]
    if hits: rs = set(glob.glob(d + "*RESULT*.md") + glob.glob(d + "COMPARISON*.md") + glob.glob(d + "VERDICT*.md")); found.append((os.path.relpath(d, R), hits, bool(rs), bool(told.search(txt(sorted(rs))))))
say(f"lanes of November and December 2026 with a rules page, not read by the four readers: {len(lanes)}; with a failed check in an output and a consequence for it on the rules page: {len(found)}; of these told on a result page: {sum(f[3] for f in found)}")
for d, h, r, t in found:
    if not t: say(f"to be read by hand ({'no result page' if not r else 'no word of a failed check on it'}): {d}; {len(h)} lines, the first: {h[0][0]}: {h[0][1]}")
say("WRD1; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled"); open(os.path.join(ME, "wrd1_scan.out"), "w", encoding="utf-8").write("\n".join(OUT) + "\n")
