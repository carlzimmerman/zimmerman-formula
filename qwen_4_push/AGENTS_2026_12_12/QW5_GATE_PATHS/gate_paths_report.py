#!/usr/bin/env python3
# QW5_GATE_PATHS report assembler: splices the generated table sections into the report body so
# no table number is transcribed by hand. Run: python3 -B gate_paths_report.py
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
# adopts nothing; changes no gate word.
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")

body = open(os.path.join(HERE, "gate_paths_report_body.txt")).read()
tables = open(os.path.join(HERE, "gate_paths_tables.out")).read()

# split on the "### Table <id>" headers
parts = re.split(r"\n(?=### Table )", tables)
sec = {}
for part in parts:
    m = re.match(r"### Table (M1|M2|P1|P2|P3|P4)\b", part)
    if not m:
        continue
    chunk = part.rstrip()
    if chunk.endswith(TERM):
        chunk = chunk[: -len(TERM)].rstrip()
    sec[m.group(1)] = chunk

for key in ("M1", "M2", "P1", "P2", "P3", "P4"):
    if key not in sec:
        raise SystemExit("missing table section " + key)
    body = body.replace("{{%s}}" % key, sec[key])

if "{{" in body:
    raise SystemExit("unreplaced marker remains")
body = body.rstrip()
if not body.endswith(TERM):
    body += "\n\n" + TERM + "\n"
else:
    body += "\n"

with open(os.path.join(HERE, "REPORT.md"), "w") as f:
    f.write(body)
print("REPORT.md written: %d lines, tables M1/M2/P1-P4 spliced" % body.count("\n"))
print(TERM)
