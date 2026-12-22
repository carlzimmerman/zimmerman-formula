#!/usr/bin/env python3
"""WBC18: download the comparison catalogues (steps 2, 3, 4) as text, one new folder each, outside the repository.

Usage: python3 -I wbc18_get_catalogues.py OUT_DIR NAME [NAME ...]      (NAME from T below, or 'triples')
Each VizieR table is saved with the row count the server reports (nrows.txt); a table is complete only if they agree.
"""
import re
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from wbc18_common import RULER, VIZIER, curl  # noqa: E402

T = {  # name: (table, columns)
    "tian": ("J/ApJS/246/4/catalog", "Gaia,RA_ICRS,DE_ICRS,Gmag,Plx,Gaia2,RA2deg,DE2deg,Gmag2,Plx2,Sep,Sepau"),
    "er18": ("J/MNRAS/480/4884/tablee1", "ID1,RA_ICRS,DE_ICRS,Gmag,plx,ID2,RA2deg,DE2deg,Gmag2,plx2,sAU"),
    "moschella1": ("J/MNRAS/514/1071/primary", "GaiaDR2-1,GaiaDR2-2,G1mag,G2mag,Plx1,Plx2,_RA,_DE"),
    "moschella2": ("J/MNRAS/514/1071/second", "GaiaDR2-1,GaiaDR2-2,G1mag,G2mag,Plx1,Plx2,_RA,_DE"),
    "superwide4": ("J/ApJS/247/66/table4", "recno,Gaia,RA_ICRS,DE_ICRS,plx,Gmag"),
    "superwide5": ("J/ApJS/247/66/table5", "recno,Gaia,RA_ICRS,DE_ICRS,plx,Gmag"),
    "superwide7": ("J/ApJS/247/66/table7", "recno,Gaia,RA_ICRS,DE_ICRS,plx,Gmag"),
    "superwide8": ("J/ApJS/247/66/table8", "recno,Gaia,RA_ICRS,DE_ICRS,plx,Gmag"),
    "wds": ("B/wds/wds", "WDS,Disc,Comp,Obs1,Obs2,pa1,pa2,sep1,sep2,mag1,mag2,RAJ2000,DEJ2000"),
    "nessi1": ("J/AJ/170/91/table1", "**"), "nessi2": ("J/AJ/170/91/table2", "**"),
    "nessi3": ("J/AJ/170/91/table3", "**"), "nessi4": ("J/AJ/170/91/table4", "**"),
    "gp1": ("J/A+A/670/A102/tableb1", "**"), "gp2": ("J/A+A/670/A102/tableb2", "**"), "gp4": ("J/A+A/670/A102/tableb4", "**"),
    "kervella2": ("J/A+A/657/A7/tablea2", "**"), "kervella3": ("J/A+A/657/A7/tablea3", "**"),
    "gcns3": ("J/A+A/649/A6/table3", "**"), "msc": ("J/ApJS/235/6/catalog", "**"), "heintz": ("J/ApJ/934/148/tablea1", "**"),
}
SHARIAT = "https://raw.githubusercontent.com/cheyanneshariat/gaia_triples/{ref}/Data/{f}"
SHARIAT_FILES = ("triples_catalog.csv", "triples_all_r_chance_score.csv", "resolved_quads_500pc.csv", "unresolved_higher_order_multiples.csv")


def nrows(table):
    for a in range(5):
        m = re.search(r"nrows=(\d+)", curl(["-G", VIZIER, "--data-urlencode", "-source=" + table, "--data-urlencode", "-meta.all"], 60))
        if m:
            return int(m.group(1))
        time.sleep(4 * (a + 1))
    return None


def count(text):
    """Data rows: lines after the dashed line of the single table block."""
    n, on = 0, False
    for line in text.split("\n"):
        if on and line.strip() and not line.startswith("#"):
            n += 1
        elif RULER.match(line):
            on = True
    return n


def main():
    out = Path(sys.argv[1])
    bad = 0
    for name in sys.argv[2:]:
        d = out / name
        d.mkdir(parents=True, exist_ok=True)
        if name == "triples":
            import json
            ref = json.loads(curl(["https://api.github.com/repos/cheyanneshariat/gaia_triples/commits/main"], 60))["sha"]
            (d / "commit.txt").write_text(ref + "\n")
            for f in SHARIAT_FILES:
                t = curl([SHARIAT.format(ref=ref, f=f)], 600)
                (d / f).write_text(t)
                print(name, f, len(t.split("\n")) - 2, "rows", flush=True)
            continue
        table, cols = T[name]
        want = nrows(table)
        got = -1
        for a in range(4):
            t = curl(["-G", VIZIER, "--data-urlencode", "-source=" + table, "--data-urlencode", "-out=" + cols if cols != "**" else "-out.all",
                      "--data-urlencode", "-out.max=unlimited"], 900)
            got = count(t)
            if got == want:
                break
            time.sleep(10 * (a + 1))
        (d / "table.tsv").write_text(t)
        (d / "nrows.txt").write_text(f"{table} server {want} received {got}\n")
        bad += got != want
        print("PASS" if got == want else "FAIL", name, table, "server", want, "received", got, flush=True)
    return bad


if __name__ == "__main__":
    sys.exit(main())
