#!/usr/bin/env python3
"""DR4G1A: blind, read-only mechanical audit of the release-day step-G1 files (spec_dr4.json, manifest_dr4.json).

NO NETWORK: socket.socket is replaced by a function that raises before anything else is imported.
Run from the repo root:  python3 -I -B closure_2026_12_02/DR4G1A_g1_blind_audit/g1_audit.py > closure_2026_12_02/DR4G1A_g1_blind_audit/g1_audit.out
It imports NO module of the release-day chain. The query forms of the chain are rebuilt here as text from the source lines
cited next to each one (the chain's code is read, never executed).
Names-and-wiring audit only. kappa = 1/2 is FITTED in this record; footings never pooled; no theory verdict here.
"""
import socket


def _no_network(*a, **k):
    raise RuntimeError("network disabled in this audit")


socket.socket = _no_network
socket.create_connection = _no_network
socket.getaddrinfo = _no_network

import hashlib, json, re
import xml.etree.ElementTree as ET
from pathlib import Path

REL = Path("dr4_push_2026_11_05/DP3_release_day/release_2026_12_02")
MAN = REL / "manifest_dr4.json"
SPEC = REL / "spec_dr4.json"
XML = REL / "datamodel/vosi_tables.xml"
TPL = Path("prep_2026/gaia_dr4_prep/dr4_ready_1/manifest_template_dr4.json")
G3Q = REL / "G3_queries.adql"
NS = "{http://esa.int/xml/EsaTapPlus}"

FAIL = []


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def hdr(s):
    print("\n" + "=" * 100 + "\n" + s + "\n" + "=" * 100)


# ------------------------------------------------------------------ 0. inputs
hdr("0. inputs (sha256)")
for p in (MAN, SPEC, XML, TPL, G3Q):
    print(f"{sha(p)}  {p}")

man = json.loads(MAN.read_text())
spec = json.loads(SPEC.read_text())
tpl = json.loads(TPL.read_text())
print("spec_dr4.json content:", json.dumps(spec))

# ------------------------------------------------------------------ 1. the published data model
root = ET.parse(XML).getroot()
T = {}          # table -> dict(size, desc, cols{name: (unit, desc, datatype)})
for tb in root.iter("table"):
    n = tb.find("name").text
    if not n.startswith("gaiadr4."):
        continue
    cols = {}
    for c in tb.findall("column"):
        u, d, dt = c.find("unit"), c.find("description"), c.find("dataType")
        cols[c.find("name").text] = ((u.text or "") if u is not None else "", (d.text or "").strip() if d is not None else "",
                                     dt.text if dt is not None else "")
    T[n] = dict(size=int(tb.get(NS + "size") or -1), desc=(tb.find("description").text or "").strip(), cols=cols)
hdr(f"1. vosi_tables.xml: {len(T)} gaiadr4 tables")


def has(table, col=None):
    t = T.get(table)
    return t is not None and (col is None or col in t["cols"])


# 1a every gaiadr4.<table>[.<column>] string in the manifest and spec
hdr("1a. every gaiadr4 name in manifest_dr4.json and spec_dr4.json against the XML")
text = MAN.read_text() + "\n" + SPEC.read_text()
names = sorted(set(re.findall(r"gaiadr4\.[a-z0-9_]+(?:\.[a-z0-9_]+)?", text)))
for nm in names:
    parts = nm.split(".")
    tab = ".".join(parts[:2])
    col = parts[2] if len(parts) == 3 else None
    ok = has(tab, col)
    extra = ""
    if not ok and tab == "gaiadr4.nss_epoch_flags":
        extra = "  (expected: the manifest records it as DataLink-only, not in TAP)"
    print(f"  {'OK  ' if ok else 'MISS'} {nm}{extra}")
    if not ok and not extra:
        FAIL.append(f"name not in XML: {nm}")

# 1b bare table keys used by the cut-12 block (no schema prefix)
hdr("1b. bare nss table keys in cut12_nss / tables.nss_group against the XML")
c12 = man["cut12_nss"]
bare = set(c12["counted_tables"]) | set(c12["excluded"]) | set(c12["two_source_tables"]) | set(c12["diagnostic"]["uncounted_tables"])
bare |= {c12["diagnostic"]["optical_pair_table"]}
for r in c12["readings"].values():
    bare |= set(r["counted_tables"])
for t in sorted(bare):
    ok = has("gaiadr4." + t)
    print(f"  {'OK  ' if ok else 'MISS'} gaiadr4.{t}" + ("" if ok or t != "nss_epoch_flags" else "  (DataLink-only per manifest)"))

# 1c column-level checks the chain depends on
hdr("1c. columns the code reads, per table (exists / unit / documented meaning)")
checks = [("gaiadr4.gaia_source", c) for c in ("source_id", "ra", "dec", "b", "parallax", "parallax_error", "parallax_over_error",
          "pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "parallax_pmra_corr", "parallax_pmdec_corr",
          "phot_g_mean_mag", "bp_rp", "ruwe", "ipd_frac_multi_peak", "radial_velocity", "radial_velocity_error",
          "radial_velocity_origin", "has_systemic_rv", "astrometry_origin", "ag", "ebpminrp", "extinction_origin",
          "non_single_star", "healpix_id", "ref_epoch")]
checks += [("gaiadr4.all_source_astrometry", c) for c in ("source_id", "ra", "dec", "parallax", "parallax_error", "pmra", "pmdec",
           "pmra_error", "pmdec_error", "ruwe", "ipd_frac_multi_peak", "phot_g_mean_mag", "in_gaia_source", "duplicated_source")]
checks += [("gaiadr4.all_source_photometry", c) for c in ("source_id", "phot_g_mean_mag")]
checks += [("gaiadr4.all_source_flags", "non_single_star"), ("gaiadr4.all_source_rvs", "radial_velocity_sys"),
           ("gaiadr4.all_source_rvs", "radial_velocity_single"), ("gaiadr4.all_source_rvs", "rv_chisq_pvalue")]
for t in ("nss_acceleration_astro", "nss_multiple_orbits", "nss_non_linear_spectro", "nss_resolved_pair", "nss_two_body_orbit",
          "nss_vim_fl", "nss_masses", "nss_multiplicity", "optical_pair"):
    for c in ("source_id", "source_id_secondary", "solution_type"):
        checks.append(("gaiadr4." + t, c))
checks.append(("gaiadr4.optical_pair", "acceleration_flag"))
for t, c in checks:
    if has(t, c):
        u, d, dt = T[t]["cols"][c]
        print(f"  OK   {t}.{c} [{u}] ({dt}): {d[:110]}")
    else:
        print(f"  --   {t}.{c}: NOT IN TABLE")

# 1d row counts recorded in the manifest = esatapplus:size
hdr("1d. row counts in the manifest against esatapplus:size in the XML (the manifest's own stated source)")
rc = []
for k, v in man["tables"].items():
    if k == "nss_group":
        for t, n in v["row_counts"].items():
            rc.append((f"tables.nss_group.row_counts.{t}", "gaiadr4." + t, n))
    else:
        rc.append((f"tables.{k}.row_count", v["confirmed"], v["row_count"]))
for t, n in c12["row_counts"].items():
    rc.append((f"cut12_nss.row_counts.{t}", "gaiadr4." + t, n))
for t, reason in c12["excluded"].items():
    m = re.search(r"row count (\d+)", reason)
    if m:
        rc.append((f"cut12_nss.excluded.{t} (in reason text)", "gaiadr4." + t, int(m.group(1))))
for key, tab, n in rc:
    x = T.get(tab, {}).get("size")
    st = "OK  " if x == n else "DIFF"
    if x != n:
        FAIL.append(f"row count {key}: manifest {n}, XML {x}")
    print(f"  {st} {key}: manifest {n:,d}  XML {x if x is None else format(x, ',d')}")

# ------------------------------------------------------------------ 2. template diff
hdr("2. template -> manifest: every template null filled? keys added / removed / changed")


def walk(a, b, path=""):
    out = []
    if isinstance(a, dict) and isinstance(b, dict):
        for k in a:
            p = f"{path}.{k}" if path else k
            if k not in b:
                out.append(("REMOVED", p, a[k], None))
            else:
                out += walk(a[k], b[k], p)
        for k in b:
            if k not in a:
                out.append(("ADDED", f"{path}.{k}" if path else k, None, b[k]))
        return out
    if a is None:
        out.append(("FILLED" if b is not None else "STILL NULL", path, None, b))
    elif a != b:
        out.append(("CHANGED", path, a, b))
    return out


diff = walk(tpl, man)
for kind in ("STILL NULL", "REMOVED", "CHANGED", "FILLED", "ADDED"):
    rows = [d for d in diff if d[0] == kind]
    print(f"\n-- {kind}: {len(rows)}")
    for _, p, a, b in rows:
        def short(x):
            s = json.dumps(x)
            return s if len(s) <= 160 else s[:157] + "..."
        if kind == "CHANGED":
            print(f"   {p}: {short(a)}  ->  {short(b)}")
        elif kind == "REMOVED":
            print(f"   {p}: was {short(a)}")
        else:
            print(f"   {p}: {short(b)}")


def nulls(x, path=""):
    if x is None:
        return [path]
    if isinstance(x, dict):
        return sum((nulls(v, f"{path}.{k}" if path else k) for k, v in x.items()), [])
    if isinstance(x, list):
        return sum((nulls(v, f"{path}[{i}]") for i, v in enumerate(x)), [])
    return []


print("\n-- every null left anywhere in the manifest:", nulls(man))

# ------------------------------------------------------------------ 3. cut 12 inventory built from the XML itself
hdr("3. every gaiadr4 table whose NAME or DESCRIPTION indicates multiple-star / orbit / acceleration / companion content")
pat = re.compile(r"nss|non.single|orbit|binar|acceleration|multiple|multiplicity|companion|resolved pair|pairs of sources|"
                 r"exoplanet|two.body|wobble|jerk", re.I)
counted = set(c12["counted_tables"])
excluded = set(c12["excluded"])
diag = set(c12["diagnostic"]["uncounted_tables"]) | {c12["diagnostic"]["optical_pair_table"]}
SOLCOLS = {"accel_ra", "acceleration_ra", "acceleration_ra_primary", "period", "period1", "eccentricity", "eccentricity1",
           "semi_amplitude_primary", "a_thiele_innes", "source_id_secondary", "source_id2", "jerk_ra"}
for n in sorted(T):
    short_n = n.split(".", 1)[1]
    by_cols = bool(SOLCOLS & set(T[n]["cols"]))
    if not (pat.search(short_n) or pat.search(T[n]["desc"]) or by_cols):
        continue
    if by_cols and not (pat.search(short_n) or pat.search(T[n]["desc"])):
        print(f"  [selected by columns only: {sorted(SOLCOLS & set(T[n]['cols']))}]")
    st = []
    if short_n in counted:
        st.append("COUNTED")
    if short_n in excluded:
        st.append("EXCLUDED")
    if short_n in diag:
        st.append("DIAGNOSTIC")
    cols = T[n]["cols"]
    sol = [c for c in ("solution_type", "period", "eccentricity", "a_thiele_innes", "acceleration_ra", "accel_ra",
                       "semi_amplitude_primary", "source_id_secondary", "source_id2", "mean_velocity", "vim_d_ra", "m1")
           if c in cols]
    print(f"  {n}  rows {T[n]['size']:,d}  manifest: {'+'.join(st) or 'NOT MENTIONED'}\n     desc: {T[n]['desc'][:230]}\n"
          f"     solution-type columns present: {sol}")

# ------------------------------------------------------------------ 4. query forms the chain will send (rebuilt as text, never sent)
hdr("4. query forms: every table and column against the XML")
SQL_KW = {"as", "and", "or", "is", "not", "null", "abs", "count", "in", "on", "join", "left", "outer", "select", "from", "where",
          "group", "by", "contains", "point", "circle", "icrs", "gaia_healpix_index", "top", "u", "t", "a", "p", "c", "e", "ids"}


def check_query(label, q, tables_by_alias):
    """columns referenced as alias.col or bare (bare -> the single FROM table)."""
    bad = []
    for alias, tab in tables_by_alias.items():
        if alias and not has(tab):
            bad.append(f"table {tab}")
    for alias, col in re.findall(r"\b([a-z])\.([a-z_0-9]+)\b", q):
        tab = tables_by_alias.get(alias)
        if tab is None:
            continue
        if not has(tab, col):
            bad.append(f"{tab}.{col}")
    if None in tables_by_alias:
        tab = tables_by_alias[None]
        sel = re.sub(r"\b[a-z]\.[a-z_0-9]+\b", " ", q)
        sel = re.sub(r"'[^']*'|\b\d+(\.\d+)?\b", " ", sel)
        for w in re.findall(r"\b[a-z_][a-z_0-9]*\b", sel.split(" FROM ")[0] + " " + (sel.split(" WHERE ", 1)[1] if " WHERE " in sel else "")):
            if w in SQL_KW or w.startswith("hpx") or w == "n":
                continue
            if not has(tab, w):
                bad.append(f"{tab}.{w}")
    print(f"  {'OK  ' if not bad else 'FAIL'} {label}" + (f"  -> missing: {sorted(set(bad))}" if bad else ""))
    if bad:
        FAIL.append(f"{label}: {sorted(set(bad))}")
    return bad


# 4a G3 (printed by the chain itself)
for i, line in enumerate(l for l in G3Q.read_text().splitlines() if l.strip()):
    m = re.search(r"FROM (gaiadr4\.[a-z_0-9]+)", line)
    check_query(f"G3 query {i:02d} ({m.group(1)})", line, {None: m.group(1)})

# 4b cut 12, DP5 fetch_nss_dr4.py: tables_to_fetch (lines 35-49) and select_cols (lines 52-53)
print()
tabs = set(c12.get("counted_tables") or [])
for r in c12["readings"].values():
    tabs |= set(r["counted_tables"])
tabs |= set(c12["diagnostic"]["uncounted_tables"])
extra = {}
if c12["diagnostic"].get("optical_pair_table"):
    tabs.add(c12["diagnostic"]["optical_pair_table"])
    extra[c12["diagnostic"]["optical_pair_table"]] = (c12["diagnostic"]["optical_pair_flag_column"],)
before = set(tabs)
tabs -= set(c12["excluded"])
two = set(c12["two_source_tables"])
print(f"  fetch_nss_dr4.tables_to_fetch with this manifest: {sorted(tabs)}")
print(f"  dropped by the 'excluded' subtraction (fetch_nss_dr4.py line 46): {sorted(before - tabs)}")
for t in sorted(tabs):
    cols = ["source_id"] + (["source_id_secondary"] if t in two else []) + ["solution_type"] + list(extra.get(t, ()))
    q = f"SELECT {', '.join('t.' + c for c in cols)} FROM gaiadr4.{t} AS t WHERE t.source_id IN (1, 2, 3)"
    check_query(f"cut 12 inlist, fetched table {t}", q, {"t": "gaiadr4." + t})
print("  the same SELECT for the diagnostic tables if they were fetched (needed by run_a17, cut12_nss_union.py lines 204-206):")
for t in sorted(before - tabs):
    cols = ["source_id"] + (["source_id_secondary"] if t in two else []) + ["solution_type"] + list(extra.get(t, ()))
    q = f"SELECT {', '.join('t.' + c for c in cols)} FROM gaiadr4.{t} AS t WHERE t.source_id IN (1, 2, 3)"
    b = []
    for c in cols:
        if not has("gaiadr4." + t, c):
            b.append(c)
    print(f"    {'OK  ' if not b else 'FAIL'} {t}: {('missing ' + str(b)) if b else 'all columns exist'}")
    if b:
        FAIL.append(f"cut 12 fetch SELECT for diagnostic table {t} (fetch_nss_dr4.select_cols): missing {b}")
# cut12_nss_union.adql_nss (lines 152-161), upload transport
for t in sorted(before):
    cols = ["t.source_id"] + (["t.source_id_secondary"] if t in two else []) + ["t.solution_type"]
    q = f"SELECT {', '.join(cols)} FROM tap_upload.ids AS u JOIN gaiadr4.{t} AS t ON t.source_id = u.source_id"
    b = [c[2:] for c in cols if not has("gaiadr4." + t, c[2:])]
    print(f"  {'OK  ' if not b else 'FAIL'} adql_nss upload form, {t}" + (f" -> missing {b}" if b else ""))

# run_a17 preconditions (cut12_nss_union.py lines 168-209) with id_files = the tables fetch_nss would write
print()
files = set(tabs)
diag_tabs = set(c12["diagnostic"]["uncounted_tables"]) | {c12["diagnostic"]["optical_pair_table"]}
missing_diag = sorted(t for t in diag_tabs if t not in files)
print(f"  run_a17 with id_files = fetched tables: diagnostic tables with no file -> KeyError: {missing_diag}")
if missing_diag:
    FAIL.append(f"run_a17 (cut12_nss_union.py lines 204-206) would raise KeyError: no file for diagnostic tables {missing_diag}, "
                "because fetch_nss_dr4.tables_to_fetch subtracts cut12_nss.excluded, which now lists them")
rec = c12.get("solution_types_recorded") or {}
for name, rd in c12["readings"].items():
    for t, types in (rd.get("own_pair_exempt") or {}).items():
        bad = [x for x in types if x not in rec.get(t, [])]
        print(f"  reading {name}: exempt types of {t} all among recorded strings: {not bad}")
# G5 gate (dr4_release_day.sh line 196)
r = (c12.get("readings") or {}).get("A17_primary") or {}
print(f"  G5 gate now: counted_tables {bool(r.get('counted_tables'))}, id_files {bool(c12.get('id_files'))}, "
      f"solution_types_recorded {bool(c12.get('solution_types_recorded'))}  -> gate {'passes' if r.get('counted_tables') and c12.get('id_files') and c12.get('solution_types_recorded') else 'fails until id_files is filled'}")

# 4c cut 13 cones: dr4_archive_fetch SPECS['dr4_all_source'] (lines 59-61), select_list / from_clause (lines 85-99), spec {} applied
print()
KEEP = ("source_id", "ra", "dec", "parallax", "parallax_error", "pmra", "pmdec", "pmra_error", "pmdec_error", "phot_g_mean_mag")
s = dict(table="gaiadr4.all_source_astrometry", alias="a", join=dict(table="gaiadr4.all_source_photometry", alias="p", key="source_id",
         kind="LEFT OUTER", columns={"phot_g_mean_mag": "phot_g_mean_mag"}), range_column="source_id")
s.update(spec)
sel = [f"a.{c}" for c in KEEP if c != "phot_g_mean_mag"] + ["p.phot_g_mean_mag"]
q = (f"SELECT {', '.join(sel)} FROM {s['table']} AS a LEFT OUTER JOIN {s['join']['table']} AS p ON p.source_id = a.source_id "
     f"WHERE (a.source_id >= 0 AND a.source_id < 34359738368)")
print("  ", q)
check_query("cut 13 dr4_all_source cone query", q, {"a": s["table"], "p": s["join"]["table"]})
for name, tab in (("dr4_gaia_source_environment", "gaiadr4.gaia_source_environment"), ("dr4_crowded_field_source", "gaiadr4.crowded_field_source")):
    qq = f"SELECT {', '.join(KEEP)} FROM {tab} WHERE healpix29 >= 0"
    cols_needed = list(KEEP) + (["healpix29"] if "environment" in name else [])
    b = [c for c in cols_needed if not has(tab, c)]
    print(f"  {'OK  ' if not b else 'FAIL'} optional spec {name} (not searched, Q10)" + (f" -> missing {b}" if b else ""))
# release_day_count_queries (lines 126-135)
for lab, tabcols in (("all_source_rows_without_a_photometry_row", [("gaiadr4.all_source_astrometry", "source_id"), ("gaiadr4.all_source_photometry", "source_id")]),
                     ("all_source_rows_with_NULL_G", [("gaiadr4.all_source_photometry", "phot_g_mean_mag")]),
                     ("sources_only_in_crowded_field_source", [("gaiadr4.crowded_field_source", "source_id")]),
                     ("sources_only_in_gaia_source_environment", [("gaiadr4.gaia_source_environment", "source_id")])):
    b = [f"{t}.{c}" for t, c in tabcols if not has(t, c)]
    print(f"  {'OK  ' if not b else 'FAIL'} count query {lab}" + (f" -> missing {b}" if b else ""))

# 4d stage-G correlation SELECT (build_catalog.py lines 430-431; dry_run_driver.py lines 99 and 176)
print()
q = "SELECT source_id, parallax_pmra_corr, parallax_pmdec_corr FROM gaiadr4.gaia_source WHERE source_id IN (1,2)"
check_query("stage-G correlation SELECT (builder async and driver sync, same text)", q, {None: "gaiadr4.gaia_source"})

# 4e manifest 'columns' block as dry_run_driver.apply_manifest_columns (lines 234-257) reads it
print()
for col in ("ruwe", "ipd_frac_multi_peak", "radial_velocity", "radial_velocity_error"):
    sp = man["columns"].get(col)
    skip = (not isinstance(sp, dict)) or (sp.get("confirmed") in (None, "base") and not sp.get("unavailable"))
    print(f"  apply_manifest_columns({col}): {'base column used, no join' if skip else 'JOIN / UNAVAILABLE path'}; "
          f"confirmed={sp.get('confirmed')!r} confirmed_table={sp.get('confirmed_table')!r}; in G3 SELECT: "
          f"{col in G3Q.read_text().split(chr(10))[0]}")

# ------------------------------------------------------------------ 5. pending / provenance
hdr("5. values in the manifest that are facts about the data: stated source and pending status")
prov = [("tables.*.row_count, tables.nss_group.row_counts, cut12_nss.row_counts, excluded reasons' row counts",
         "VOSI /tables esatapplus:size (the TAP table list), not a COUNT query", "not marked pending"),
        ("cut12_nss.solution_types_recorded.nss_resolved_pair", c12.get("solution_types_source"), "SELECT DISTINCT 'to be added at G5'"),
        ("cut13_third_star.counts_recorded_before_opening", man["cut13_third_star"]["counts_recorded_before_opening"].get("_status"), "PENDING (three nulls)"),
        ("cut12_nss.id_files", "empty {}", "PENDING: filled at G5 (fetch_nss_dr4 report)"),
        ("data_model.read_at_utc", man["data_model"]["read_at_utc"], f"fetched_utc.txt says {(REL / 'datamodel/fetched_utc.txt').read_text().strip()}")]
for a, b, c in prov:
    print(f"  {a}\n     source: {b}\n     status: {c}")

hdr("SUMMARY")
print(f"mechanical failures: {len(FAIL)}")
for f in FAIL:
    print("  -", f)
