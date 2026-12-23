#!/usr/bin/env python3
"""FTC1: reads every number's source again. Each entry of evidence.json names a file and words that must stand in it.
  python3 -B ftc1_evidence.py            exit 0 if all stand; writes ftc1_evidence.out
  python3 -B ftc1_evidence.py --mutate   one entry's words are changed; must be caught (exit 1)"""
import json, os, sys
H = os.path.dirname(os.path.abspath(__file__)); R = os.path.abspath(os.path.join(H, "..", "..")); M = "--mutate" in sys.argv
E = json.load(open(os.path.join(H, "evidence.json"))); L = []; bad = 0
if M: E[14]["words"] = E[14]["words"].replace("217.9", "207.9")
for e in E:
    if e["file"] == "web": L.append(f"WEB   {e['gate']:5s} {e['kind']:6s} {e['what']}: {e['words']}"); continue
    p = os.path.join(R, e["file"]); t = open(p, encoding="utf-8").read() if os.path.exists(p) else ""; i = t.find(e["words"]); ok = i >= 0; bad += not ok
    L.append(f"{'OK   ' if ok else 'FAIL '} {e['gate']:5s} {e['kind']:6s} {e['what']}: {e['file']}:{t[:i].count(chr(10)) + 1 if ok else '-'}")
L.append(f"{len(E)} entries, {bad} not found"); print("\n".join(L)); open(os.path.join(H, "ftc1_evidence_MUTATE.out" if M else "ftc1_evidence.out"), "w").write("\n".join(L) + "\n"); sys.exit(1 if bad else 0)
