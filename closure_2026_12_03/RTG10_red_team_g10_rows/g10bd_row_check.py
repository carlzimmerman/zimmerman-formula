#!/usr/bin/env python3
"""G10b / G10d (12-08a) row check: every `path:line` "excerpt" in G10BD_ROW_2026-12-08a.md is on that line of that file (working tree).

  python3 -I g10bd_row_check.py <repo root> [--twin]

--twin plants a wrong excerpt and must exit 1. Adopts nothing.
"""
import os, re, sys


def main(argv):
    twin = "--twin" in argv; root = [a for a in argv[1:] if a != "--twin"][0]
    lane = os.path.join(root, "closure_2026_12_03", "RTG10_red_team_g10_rows")
    text = open(os.path.join(lane, "G10BD_ROW_2026-12-08a.md")).read().replace("\n", " ")
    text = re.sub(r"\s+", " ", text)
    cites = re.findall(r"`([^`\s]+):(\d+)`\s+\"([^\"]+)\"", text)
    # a second excerpt on the same line is written `path:line` "a"; ... or cited again; pick up '"x" ... ' pairs only
    if twin:
        cites = [(p, n, e.replace("+0.170", "+0.710")) for p, n, e in cites]
    lines = []; bad = 0
    for p, n, e in cites:
        try:
            src = open(os.path.join(root, p)).read().split("\n")[int(n) - 1]
        except (OSError, IndexError):
            src = None
        ok = src is not None and re.sub(r"\s+", " ", e) in re.sub(r"\s+", " ", src)
        bad += (not ok)
        lines.append(f"  [{'ok' if ok else 'MISSING'}] {p}:{n} \"{e[:70]}\"")
    lines.append(f"G10b / G10d (12-08a) row check{' [TWIN: planted wrong excerpt]' if twin else ''}: {len(cites)} citations, {bad} failures")
    out = "\n".join(lines) + "\n"; print(out, end="")
    open(os.path.join(lane, "g10bd_row_check_TWIN.out" if twin else "g10bd_row_check.out"), "w").write(out)
    return 0 if (bad == 0 and len(cites) >= 6) else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
