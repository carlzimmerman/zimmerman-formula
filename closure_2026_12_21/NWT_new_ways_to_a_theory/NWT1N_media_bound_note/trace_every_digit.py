#!/usr/bin/env python3
"""NWT1N: test of trace_numbers.py. In temporary copies of the note, one change at a time:
  (a) every digit of the title block and the body becomes each of the other nine digits;
  (b) every number word (two, half, ...) becomes another one;
  (c) every traced number, formula, cross reference or citation trades places with the next different one of its kind.
The trace must report each change. Layout lengths, comments and the names of labels and citation keys are left out of (a); (c) covers the
latter two. Controls: the unchanged copy must pass at the start and at the end of every worker. A crash of the trace counts as a miss."""
import contextlib, io, os, re, shutil, sys, tempfile
from concurrent.futures import ProcessPoolExecutor
H = os.path.dirname(os.path.abspath(__file__)); T = "media_response_bound_2026.tex"; tex = open(os.path.join(H, T), encoding="utf-8").read()
a, b = tex.index(r"\title{"), tex.index(r"\begin{thebibliography}")
NOTE = [m.span() for m in re.finditer(r"(?m:(?<!\\)%.*$)", tex)]
skip = NOTE + [m.span() for m in re.finditer(r"\\\\\[[^\]]*\]|\\setlength\{[^}]*\}\{[^}]*\}|\\vspace\{[^}]*\}|\\(?:cite|ref|eqref|label)\{[^}]*\}|\\V\{[^}]*\}", tex)]
free = lambda i, S=skip: a < i < b and not any(s <= i < e for s, e in S)
NW = r"(?i)\b(two|three|four|five|six|seven|eight|nine|ten|eleven|twelve|dozen|hundred|thousand|million|billion|half|third|quarter|twice|double)\b"
TO = {"two": "three", "three": "four", "four": "five", "half": "third", "quarter": "fifth", "third": "fourth"}
jobs = [("digit", m.start(), tex[:m.start()] + d + tex[m.end():]) for m in re.finditer(r"\d", tex) if free(m.start()) for d in "0123456789" if d != m.group()]
jobs += [("word", m.start(), tex[:m.start()] + TO[m.group().lower()] + tex[m.end():]) for m in re.finditer(NW, tex) if free(m.start())]
V = r"\\V\{[^}]*\}\{(?:[^{}]|\{[^{}]*\})*\}"; inV = [m.span() for m in re.finditer(V, tex)]
for kind, pat in (("traced", V), ("formula", r"\$[^$]*\$"), ("reference", r"\\(?:cite|ref|eqref)\{[^}]*\}")):
    p = [m for m in re.finditer(pat, tex) if a < m.start() < b and not any(s <= m.start() < e for s, e in NOTE) and (kind == "traced" or not any(s <= m.start() < e for s, e in inV)) and (kind != "formula" or re.search(r"\d", m.group()))]
    for m, q in zip(p, p[1:]):
        if m.group() != q.group() and m.end() <= q.start(): jobs.append((f"trade of {kind}s", m.start(), tex[:m.start()] + q.group() + tex[m.end():q.start()] + m.group() + tex[q.end():]))
def work(J):
    bad = []
    with tempfile.TemporaryDirectory() as d:
        n = os.path.join(d, "NWT1N_media_bound_note"); shutil.copytree(H, n, ignore=shutil.ignore_patterns("__pycache__")); f = os.path.join(n, "trace_numbers.py")
        for l in ("NWT1_response_bound", "NWT1R_blind_review"): os.symlink(os.path.join(H, "..", l), os.path.join(d, l))
        code = compile(open(f, encoding="utf-8").read(), f, "exec")
        def run(t):
            open(os.path.join(n, T), "w", encoding="utf-8").write(t); o = io.StringIO()
            with contextlib.redirect_stdout(o):
                try: exec(code, {"__name__": "__main__", "__file__": f}); return "no exit code", ""
                except SystemExit as e: return e.code, o.getvalue()
                except Exception as e: return "crash", repr(e)
        assert run(tex)[0] == 0, "control: the unchanged text must pass"
        for k, i, t in J:
            c, o = run(t)
            if c != 1 or "WRONG" not in o: bad.append((k, c, " ".join(tex[max(0, i-50):i+40].split())))
        assert run(tex)[0] == 0, "control: the unchanged text must pass"
    return bad
if __name__ == "__main__":
    sys.argv = sys.argv[:1]; os.environ.pop("NWT1N_MUTATE", None)
    with ProcessPoolExecutor(8) as ex: bad = [x for r in ex.map(work, [jobs[w::8] for w in range(8)]) for x in r]
    kinds = list(dict.fromkeys(k for k, _, _ in jobs)); out = [f"MISSED {k} ({c}): {s}" for k, c, s in bad]
    out += [f"{k}: {sum(j[0] == k for j in jobs)} changes, {sum(x[0] == k for x in bad)} missed" for k in kinds] + [f"all: {len(jobs)} single changes, {len(jobs) - len(bad)} reported, {len(bad)} missed"]
    open(os.path.join(H, "trace_every_digit.out"), "w", encoding="utf-8").write("\n".join(out) + "\n"); print("\n".join(out)); sys.exit(1 if bad else 0)
