#!/usr/bin/env python3
"""DR4RES1 audit twins: the audit must fail on a scratch copy of the note with one planted fault. The kit's own .tex
is never touched; each copy lives in a temporary folder and is deleted.

  python3 -I -B closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_audit_twin.py

  T1 one number altered: the last digit of the first Milky Way result number in the note is changed (C3 must fail)
  T2 the PARTIAL mark removed from the first page, or planted if the build is FINAL (C10 must fail)
  T3 a forbidden sentence planted: "The data confirmed the theory." (C7 must fail)
  T4 one plotted value altered in a scratch copy of the figures (fig6, first registered bin's r_b + 0.001) (C15 must fail)
  T5 a wording sentence planted: "These bins favour form B." (C16 must fail)
Output: DR4RES1_audit_MUTATE.out. Exit 0 only if every twin bites.
"""
import socket


def _no_network(*a, **k):
    raise RuntimeError("network disabled")


socket.socket = _no_network
socket.create_connection = _no_network
socket.getaddrinfo = _no_network

import json, os, re, shutil, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
TEX = os.path.join(HERE, "DR4RES1_gaia_dr4_results_2026.tex")


def first_numeric(tex, facts):
    roles = {f["id"]: f["role"] for f in facts["facts"]}
    for m in re.finditer(r"\\src\{([^{}]+)\}\{(-?\+?\d[\d.]*)\}", tex.split("\\begin{document}", 1)[1]):
        if roles.get(m.group(1)) == "number" and m.group(1).startswith("mw."):     # a Milky Way result number
            return m
    return None


def main():
    tex = open(TEX, encoding="utf-8").read()
    facts = json.load(open(os.path.join(HERE, "DR4RES1_facts.json"), encoding="utf-8"))
    off = len(tex.split("\\begin{document}", 1)[0]) + len("\\begin{document}")
    twins = []
    m = first_numeric(tex, facts)
    v = m.group(2)
    nv = v[:-1] + str((int(v[-1]) + 1) % 10)
    s, e = off + m.start(2), off + m.end(2)
    twins.append(("T1 one number altered", f"fact {m.group(1)}", tex[:s] + nv + tex[e:], "C3"))
    if "\\partialbanner{" in tex:
        i = tex.index("\\partialbanner{")
        j = tex.index("\n", i)
        twins.append(("T2 PARTIAL mark removed", "first page", tex[:i] + tex[j:], "C10"))
    else:
        i = tex.index("\\begin{document}") + len("\\begin{document}")
        twins.append(("T2 PARTIAL mark planted on a FINAL build", "first page", tex[:i] + "\n\\partialbanner{0}" + tex[i:], "C10"))
    i = tex.index("\\end{document}")
    twins.append(("T3 forbidden sentence planted", "end of the note", tex[:i] + "The data confirmed the theory.\n" + tex[i:], "C7"))
    twins.append(("T4 one plotted value altered (fig6 first bin r_b + 0.001)", "scratch copy of figures/", tex, "C15"))
    twins.append(("T5 wording sentence planted", "end of the note", tex[:i] + "These bins favour form B.\n" + tex[i:], "C16"))
    out, ok_all = ["DR4RES1 audit twins (scratch copies of the note; the kit's .tex is not touched)"], True
    T = tempfile.mkdtemp(prefix="dr4res1_twin_")
    try:
        for name, where, text, must in twins:
            p = os.path.join(T, "DR4RES1_gaia_dr4_results_2026.tex")
            open(p, "w", encoding="utf-8").write(text)
            extra = []
            if must == "C15":
                fd = os.path.join(T, "figures")
                shutil.rmtree(fd, ignore_errors=True)
                shutil.copytree(os.path.join(HERE, "figures"), fd)
                dp = os.path.join(fd, "fig6_data.json")
                d = json.load(open(dp, encoding="utf-8"))
                d["plotted"]["bins"][0]["r_b"] += 0.001
                json.dump(d, open(dp, "w", encoding="utf-8"), indent=1, sort_keys=True)
                extra = ["--fig-dir", fd]
            r = subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "DR4RES1_audit.py"), "--tex", p] + extra, cwd=ROOT, capture_output=True, text=True)
            fails = [l.split(" ")[1] for l in r.stdout.splitlines() if l.startswith("FAIL ")]
            bites = r.returncode == 1 and must in fails
            ok_all &= bites
            out.append(f"{'BITES' if bites else 'DOES NOT BITE'} {name} ({where}): audit exit {r.returncode}; failing checks {', '.join(fails) or 'none'}; "
                       f"{must} must fail")
            detail = [l for l in r.stdout.splitlines() if l.startswith(f"FAIL {must}")]
            idx = r.stdout.splitlines().index(detail[0]) if detail else None
            if idx is not None:
                out += ["    " + l.strip() for l in r.stdout.splitlines()[idx + 1: idx + 3] if l.startswith("     -")]
    finally:
        shutil.rmtree(T, ignore_errors=True)
    out.append(f"MUTATE: {sum(1 for l in out if l.startswith('BITES'))} of {len(twins)} twins bite (all must)")
    open(os.path.join(HERE, "DR4RES1_audit_MUTATE.out"), "w").write("\n".join(out) + "\n")
    print("\n".join(out))
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())
