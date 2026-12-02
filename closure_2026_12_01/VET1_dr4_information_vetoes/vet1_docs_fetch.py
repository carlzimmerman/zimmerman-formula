#!/usr/bin/env python3
"""VET1 documentation fetch: plain HTTP GETs of public ESA Gaia DR4 documentation pages (HTML only).

No archive / TAP query, no login, no data. The only network use of the VET1 lane. Each page is saved under docs/
and recorded in docs/docs_manifest.json with URL, UTC time, HTTP status, bytes and sha256. On refusal or throttling
the request is retried with back-off a few times, then recorded as failed and skipped.

  python3 -B closure_2026_12_01/VET1_dr4_information_vetoes/vet1_docs_fetch.py
kappa = 1/2 FITTED; footings never pooled. VET1 has no verdict weight for any theory.
"""
import sys
sys.dont_write_bytecode = True
import datetime, hashlib, json, time, urllib.error, urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
DOCS = HERE / "docs"
BASE = "https://gea.esac.esa.int/archive/documentation/GDR4/"
PAGES = {
    "dm_spurious_signal.html": "Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_spurious_signal.html",
    "dm_all_source_astrometry.html": "Gaia_archive/chap_datamodel/sec_dm_all--source_catalogues/ssec_dm_all_source_astrometry.html",
    "dm_all_source_rvs.html": "Gaia_archive/chap_datamodel/sec_dm_all--source_catalogues/ssec_dm_all_source_rvs.html",
    "dm_gaia_source.html": "Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_gaia_source.html",
    "cu7var_spursig_intro.html": "Data_analysis/chap_cu7var/sec_cu7var_spursig/ssec_cu7var_spursig_intro.html",
    "cu7var_spursig_properties.html": "Data_analysis/chap_cu7var/sec_cu7var_spursig/ssec_cu7var_spursig_properties.html",
    "cu7var_spursig_calibration.html": "Data_analysis/chap_cu7var/sec_cu7var_spursig/ssec_cu7var_spursig_calibration.html",
    "cu7var_spursig_processing.html": "Data_analysis/chap_cu7var/sec_cu7var_spursig/ssec_cu7var_spursig_processing.html",
    "cu7var_spursig_qa.html": "Data_analysis/chap_cu7var/sec_cu7var_spursig/ssec_cu7var_spursig_qa.html",
    "cu9val_var_spur.html": "Catalogue_consolidation/chap_cu9val/sec_cu9val_vari/ssec_cu9val_var_spur.html",
}
WAITS = (10, 30, 90)


def main(argv=None):
    names = (argv if argv is not None else sys.argv[1:]) or list(PAGES)
    DOCS.mkdir(exist_ok=True)
    mf = DOCS / "docs_manifest.json"
    man = json.load(open(mf)) if mf.exists() else {"note": "VET1 documentation pages; plain HTTP GET of public HTML; "
                                                           "no archive query. Saved before any VET1 data row is read.",
                                                   "pages": []}
    for name in names:
        url = BASE + PAGES[name]
        rec = {"file": name, "url": url}
        for attempt in range(len(WAITS) + 1):
            t = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "research-doc-reader/1.0"})
                with urllib.request.urlopen(req, timeout=60) as r:
                    body = r.read(); status = r.status
                (DOCS / name).write_bytes(body)
                rec.update(utc=t, status=status, bytes=len(body), sha256=hashlib.sha256(body).hexdigest(), attempts=attempt + 1)
                break
            except (urllib.error.URLError, TimeoutError, ConnectionError) as e:
                code = getattr(e, "code", None)
                rec.setdefault("errors", []).append(f"{t} {type(e).__name__} {code} {str(e)[:120]}")
                if attempt == len(WAITS):
                    rec.update(utc=t, status=code, bytes=0, sha256=None, attempts=attempt + 1, failed=True)
                    break
                time.sleep(WAITS[attempt])
        print(json.dumps(rec), flush=True)
        man["pages"] = [p for p in man["pages"] if p["file"] != name] + [rec]
        time.sleep(2)
    json.dump(man, open(mf, "w"), indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
