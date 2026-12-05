"""One-off format probe for the DR4 epoch-RV DataLink products (owner decision 2026-12-05e). Two anonymous requests, one
at a time: EPOCH_PARAMETERS_RVS_SINGLE for the first 3 RV stars, EPOCH_PARAMETERS_RVS_DOUBLE for the first 50.
Prints only: HTTP status, content type, size, the column names / datatypes, the number of data rows and the rows per
source_id. NEVER prints a data row or any RV value. Raw bodies are kept gzip-compressed, unread, in rv/probe/."""
import csv, gzip, io, subprocess, sys
from pathlib import Path

REPO = Path(sys.argv[1])
BASE = REPO / "real_research/data/widebinaries/dr4ea1"
OUT = BASE / "rv" / "probe"; OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(REPO / "closure_2026_12_03/DR4EA1_epoch_screen"))
import ea1rv_fetch as F  # noqa: E402

ids = F.stars()
print("stars", len(ids))
for prod, n in (("RS", 3), ("RD", 50)):
    part = OUT / f"probe_{prod}.part"
    hdr = OUT / f"probe_{prod}.headers"
    data = (f"RETRIEVAL_TYPE={F.PRODUCTS[prod]}&DATA_STRUCTURE=DATAMODEL_GAIA&FORMAT=ecsv&RELEASE=Gaia%20DR4&ID="
            + ",".join(map(str, ids[:n])))
    p = subprocess.run(["curl", "-sS", "-A", F.UA, "-X", "POST", "--data-binary", "@-", "-H",
                        "Content-Type: application/x-www-form-urlencoded", "-D", str(hdr), "-o", str(part), "-w",
                        "%{http_code} %{size_download} %{content_type}", "--max-time", "900", "--connect-timeout", "60",
                        F.URL], input=data.encode(), capture_output=True)
    print(f"== {prod} ({F.PRODUCTS[prod]}, {n} ids): curl exit {p.returncode}; {p.stdout.decode()}; "
          f"stderr {p.stderr.decode()[-200:]!r}")
    if not part.exists():
        continue
    body = part.read_bytes()
    with gzip.open(OUT / f"probe_{prod}.body.gz", "wb") as g:
        g.write(body)
    part.unlink()
    print("first bytes:", body[:12])
    if body[:2] == b"PK":
        print("ZIP archive: not parsed by the probe"); continue
    text = body.decode("utf-8", "replace")
    names = [ln.strip() for ln in text.splitlines() if ln.startswith("#") and "name:" in ln]
    print(f"{len(names)} column definitions:"); print("\n".join("  " + x[:110] for x in names))
    lines = [ln for ln in io.StringIO(text) if not ln.startswith("#") and ln.strip()]
    if lines:
        head = next(csv.reader(lines[:1]))
        print("header line:", head)
        rows = list(csv.reader(lines[1:]))
        i = head.index("source_id") if "source_id" in head else None
        per = {}
        if i is not None:
            for r in rows:
                per[r[i]] = per.get(r[i], 0) + 1
        print(f"data rows {len(rows)}; source_ids with rows {len(per)}; rows per id {sorted(per.values())}")
    else:
        print("no data lines; body length", len(body))
