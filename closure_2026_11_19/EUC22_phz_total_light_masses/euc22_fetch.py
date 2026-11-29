#!/usr/bin/env python3
"""EUC22 fetch.  Frozen criteria: FROZEN_CRITERIA.md section 1.

For every lens of EUC1's sample P with a MER_object_id in ECLIPSE_object_catalogue.csv, query the public Euclid
Archive System TAP (anonymous) for its rows in dr1.phz_physical_parameters_wide and dr1.mer_catalogue_wide_survey.
Raw CSV replies go to --raw-dir (outside git) with a sha256 manifest; nothing is graded here.

  python3 -I euc22_fetch.py --data-dir <dir with ECLIPSE_object_catalogue.csv> --raw-dir <empty dir outside git>
"""
import argparse, csv, hashlib, os, sys, time, urllib.parse, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
TAP = "https://eas.esac.esa.int/tap-server/tap/sync"
AGENT = "python-research-client/1.0"
CHUNK = 250
Q = {
    "phz": ("SELECT object_id, phz_pp_median_stellarmass, phz_pp_68_stellarmass, phz_pp_median_redshift, "
            "phz_pp_median_massformed, phys_param_flags, quality_flag FROM dr1.phz_physical_parameters_wide "
            "WHERE object_id IN (%s)"),
    "mer": ("SELECT object_id, right_ascension, declination, det_quality_flag, spurious_flag, blended_prob, "
            "deblended_flag, kron_radius, flux_vis_4fwhm_aper, flux_vis_sersic FROM dr1.mer_catalogue_wide_survey "
            "WHERE object_id IN (%s)"),
}


def query(adql):
    data = urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=adql)).encode()
    for attempt in range(3):
        try:
            req = urllib.request.Request(TAP, data=data, headers={"User-Agent": AGENT})
            with urllib.request.urlopen(req, timeout=300) as r:
                return r.read()
        except Exception as e:
            print("  retry", attempt, type(e).__name__, str(e)[:120]); time.sleep(5 * (attempt + 1))
    sys.exit("TAP query failed three times")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", required=True); ap.add_argument("--raw-dir", required=True)
    a = ap.parse_args()
    os.makedirs(a.raw_dir, exist_ok=True)
    P = [r["unique_identifier"] for r in csv.DictReader(open(os.path.join(
        REPO, "closure_2026_11_12/EUC1_eclipse_saturation_ceiling/euc1_per_lens.csv")))]
    obj = {r["Unique_Identifier"]: r for r in csv.DictReader(open(os.path.join(a.data_dir, "ECLIPSE_object_catalogue.csv")))}
    ids = sorted({int(obj[i]["MER_object_id"]) for i in P if obj[i]["MER_object_id"].strip()})
    print("P lenses %d, with MER id %d (unique ids %d)" % (len(P), sum(1 for i in P if obj[i]["MER_object_id"].strip()), len(ids)))
    man = []
    for key, tmpl in Q.items():
        for k in range(0, len(ids), CHUNK):
            body = query(tmpl % ",".join(str(x) for x in ids[k:k + CHUNK]))
            fn = "%s_%03d.csv" % (key, k // CHUNK)
            open(os.path.join(a.raw_dir, fn), "wb").write(body)
            man.append((fn, len(body), hashlib.sha256(body).hexdigest()))
            print("  %s  %d bytes" % (fn, len(body))); time.sleep(0.5)
    with open(os.path.join(a.raw_dir, "MANIFEST.csv"), "w") as f:
        f.write("file,bytes,sha256\n")
        for m in man: f.write("%s,%d,%s\n" % m)
    print("files %d, bytes %d" % (len(man), sum(m[1] for m in man)))


if __name__ == "__main__":
    main()
