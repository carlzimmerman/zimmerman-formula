#!/usr/bin/env python3
"""DR4CS1 fetch-and-build lane: transport check of the shell extract, the candidate-component id list (after cut 6)
with DR3 counterparts from the bulk dr3_neighbourhood, and the field-star sample definition. No velocity is read,
printed or summarised: only identifiers, positions-free counts, and the 16 extract columns compared for equality.

  python3 -B .../cs1fb_ids.py transport      shell rows with parallax > 3.5 mas against the 12-02 ARCHIVE chunks (all 16
                                             columns, equality only) and the Sigma_18 map against 28588a48...
  python3 -B .../cs1fb_ids.py ids            component ids of the shell candidates after cut 6; field-star sample
  python3 -B .../cs1fb_ids.py dr3 [--project-only] [--workers 2] [--cap-gb 30]
                                             DR3 counterparts of those components from ESA's bulk Cross_match/Dr3Neighbourhood
                                             (row groups chosen by the footer source_id statistics; projected bytes first)

kappa = 1/2 FITTED; footings never pooled; adopts nothing; says nothing about any theory.
"""
import sys
sys.dont_write_bytecode = True
import argparse, hashlib, inspect, json, os, time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
DATA = REPO / "real_research" / "data" / "widebinaries" / "dr4cs1_shell"
SUB = Path("real_research") / "data" / "widebinaries" / "dr4_extract"
SEXT = DATA / "side" / SUB
LIVE = REPO / SUB
SF_DIR = DATA / "stage_F"
IDS = DATA / "ids"
SIGMA18_SHA = "28588a481b11cb356a5cefe7e1af3712f967e82d64d8847ce87b379d4a5088f7"
SHELL_OLD = '        "d<250": dist < 250,\n'
RET_OLD = "    return keep, flow, table\n"


def sha_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read_chunk(path):
    from astropy.io import fits
    with fits.open(path, memmap=True) as h:
        d = h[1].data
        return {c: np.array(d[c]) for c in d.columns.names}, [c.format for c in h[1].columns]


def cmd_transport(a):
    out, ok = {}, True
    for k in range(12):
        s, fs = read_chunk(SEXT / f"chunk_{k:02d}.fits")
        r, fr = read_chunk(LIVE / f"chunk_{k:02d}.fits")
        m = s["parallax"] > 3.5
        s = {c: v[m] for c, v in s.items()}
        os_, or_ = np.argsort(s["source_id"]), np.argsort(r["source_id"])
        s = {c: v[os_] for c, v in s.items()}; r = {c: v[or_] for c, v in r.items()}
        same_ids = len(s["source_id"]) == len(r["source_id"]) and np.array_equal(s["source_id"], r["source_id"])
        diff = {}
        if same_ids:
            for c in r:
                x, y = s[c], r[c]
                eq = np.array_equal(x, y, equal_nan=True) if x.dtype.kind == "f" else np.array_equal(x, y)
                if not eq:
                    same = ((x == y) | (np.isnan(x) & np.isnan(y))) if x.dtype.kind == "f" else (x == y)
                    diff[c] = int((~same).sum())
        rec = dict(shell_rows_parallax_gt_3p5=int(len(s["source_id"])), archive_rows=int(len(r["source_id"])), same_ids=bool(same_ids),
                   only_shell=int(len(np.setdiff1d(s["source_id"], r["source_id"]))), only_archive=int(len(np.setdiff1d(r["source_id"], s["source_id"]))),
                   columns_equal=list(s) == list(r), formats_equal=fs == fr, value_differences=diff)
        ok &= same_ids and not diff and rec["columns_equal"] and rec["formats_equal"]
        out[f"{k:02d}"] = rec
        print(f"chunk {k:02d}: shell(plx>3.5) {rec['shell_rows_parallax_gt_3p5']:,} archive {rec['archive_rows']:,} same ids {same_ids} "
              f"differences {diff}", flush=True)
    s18 = sha_file(SEXT / "sigma18_hpx7.fits")
    res = dict(check="W1-shell B6: shell extract restricted to parallax > 3.5 mas (inside 286 pc) against the 12-02 archive chunks "
                     "(real_research/data/widebinaries/dr4_extract/chunk_*.fits, read only); Sigma_18 map against the 12-02 file",
               chunks=out, sigma18_sha256=s18, sigma18_equal_1202=s18 == SIGMA18_SHA,
               word="TRANSPORT IDENTICAL" if (ok and s18 == SIGMA18_SHA) else "TRANSPORT DIFFERS")
    (HERE / "w1s_transport_check.json").write_text(json.dumps(res, indent=1) + "\n")
    print(res["word"], "; sigma18 equal:", res["sigma18_equal_1202"])
    return 0 if res["word"] == "TRANSPORT IDENTICAL" else 2


def cut_masks(S, a, b):
    """the frozen frozen_cuts with the shell line and a return of its cut dict (two source-text replacements)."""
    sys.path.insert(0, str(REPO / "prep_2026" / "gaia_dr4_prep" / "catalog_builder"))
    import build_catalog as BC
    src = inspect.getsource(BC.frozen_cuts)
    assert src.count(SHELL_OLD) == 1 and src.count(RET_OLD) == 1
    src = src.replace(SHELL_OLD, '        "250<=d<500": (dist >= 250) & (dist < 500),\n').replace(RET_OLD, "    return keep, flow, table, cut\n")
    src = src.replace("def frozen_cuts(", "def _cs1_cuts_with_masks(", 1)
    exec(compile(src, "<dr4cs1 cut masks>", "exec"), BC.__dict__)
    n = len(S["source_id"]); Sn = dict(S)
    Sn.update(ruwe=np.zeros(n), ipd_frac_multi_peak=np.zeros(n), radial_velocity=np.full(n, np.nan),
              radial_velocity_error=np.full(n, np.nan), non_single_star=np.zeros(n, np.int16))
    keep, flow, table, cut = BC._cs1_cuts_with_masks(Sn, a, b, np.zeros(len(a)), {"third": np.zeros(len(a), bool)})
    return cut, flow


def cmd_ids(a):
    IDS.mkdir(parents=True, exist_ok=True)
    S = dict(np.load(SEXT / "stage_A.npz"))
    Dd = np.load(SEXT / "stage_D.npz")                       # stage F's candidates = stage D with s < S_KDE_AU (builder _f)
    sel = 1000 / S["parallax"][Dd["a"]] * Dd["th"] < 200_000.0
    fa, fb = Dd["a"][sel], Dd["b"][sel]
    cut, flow = cut_masks(S, fa, fb)
    names = list(cut)[:6]
    assert names == ["|b|>15", "G<17 both", "250<=d<500", "plx S/N>=40 both", "plx consistency", "2<s<30 kAU"], names
    m = np.ones(len(fa), bool)
    for nm in names:
        m &= cut[nm]
    comp = np.unique(np.concatenate([S["source_id"][fa[m]], S["source_id"][fb[m]]]))
    np.save(IDS / "cs1_components_after_cut6.npy", comp)
    with open(IDS / "cs1_components_after_cut6.csv", "w") as f:
        f.write("source_id\n")
        for x in comp.tolist():
            f.write(f"{x}\n")
    # the Q3 field sample (lead's rule, departure D-CS1-FB-08): cs1_field.py's field (not a component of any pair surviving
    # cuts 1,2,4,5,6 at any distance, nor of a shell cut-6 survivor; passing cuts 1,2,4,7,8 alone; 250 <= 1000/plx < 500),
    # then 300,000 drawn uniformly without replacement by numpy default_rng(20261203).choice
    sys.path.insert(0, str(HERE.parent))
    import cs1_field as CFd
    B4 = {k: S[k] for k in ("source_id", "b", "phot_g_mean_mag", "parallax", "parallax_error", "ruwe", "ipd_frac_multi_peak", "ra", "dec")}
    keep_any, flow_any = CFd.candidate_cut_flow(B4, fa, fb, dist_range=None)
    cand_any = np.unique(np.concatenate([S["source_id"][fa[keep_any]], S["source_id"][fb[keep_any]]]))
    with np.errstate(divide="ignore", invalid="ignore"):
        dst = 1000.0 / S["parallax"]
    fieldq = ((dst >= 250) & (dst < 500)) & CFd.star_cuts(B4) & ~np.isin(S["source_id"], np.union1d(cand_any, comp))
    fidx = np.flatnonzero(fieldq)
    NQ3 = 300_000
    pick = np.sort(np.random.default_rng(20261203).choice(fidx, size=min(NQ3, len(fidx)), replace=False))
    q3_ids = S["source_id"][pick]
    np.save(IDS / "cs1_field_q3_sample.npy", q3_ids)
    C = np.load(SEXT / "stage_C.npz")
    in_pair = np.zeros(len(S["source_id"]), bool)
    in_pair[C["a"]] = True; in_pair[C["b"]] = True
    nn = np.load(SEXT / "stage_B.npz")["n_nbr"]
    dstar = 1000.0 / S["parallax"]
    field = ~in_pair
    np.savez(IDS / "cs1_field_sample.npz", source_id=S["source_id"][field], in_shell_single_star_distance=((dstar >= 250) & (dstar < 500))[field],
             crowded_gt30_neighbours=(nn > 30)[field])
    rec = dict(step="component ids after cut 6 and the field-star sample definition",
               candidates_with_s_lt_200kau=int(len(fa)), pairs_after_cut6=int(m.sum()), components_after_cut6=int(len(comp)),
               cut_flow_first6=[(nm, int(np.logical_and.reduce([cut[x] for x in names[:i + 1]]).sum())) for i, nm in enumerate(names)],
               components_csv=str((IDS / "cs1_components_after_cut6.csv").relative_to(REPO)),
               components_csv_sha256=sha_file(IDS / "cs1_components_after_cut6.csv"),
               field_definition=("every star of the shell base extract (stage A: WHERE as W1 with parallax > 1.75 mas, all of it) that is NOT a "
                                 "component of any stage-C candidate pair (the builder's initial pair search, s < 1 pc, before cleaning); "
                                 "columns: source_id, in_shell_single_star_distance (250 <= 1000/parallax < 500), crowded_gt30_neighbours "
                                 "(stage B, n_nbr > 30: excluded from the pair search, so never a candidate)"),
               field_file=str((IDS / "cs1_field_sample.npz").relative_to(REPO)), field_file_sha256=sha_file(IDS / "cs1_field_sample.npz"),
               n_field=int(field.sum()), n_field_in_shell=int(((dstar >= 250) & (dstar < 500) & field).sum()),
               n_field_crowded=int(((nn > 30) & field).sum()), n_base=int(len(S["source_id"])),
               q3_field_definition=("cs1_field.py's field: 250 <= 1000/parallax < 500, cuts 1,2,4,7,8 passed alone (cs1_field.star_cuts), not a "
                                    "component of any stage-F pair surviving cuts 1,2,4,5,6 at any distance (cs1_field.candidate_cut_flow, "
                                    "dist_range None) nor of a shell cut-6 survivor; 300,000 drawn by numpy.random.default_rng(20261203)"
                                    ".choice(indices, 300000, replace=False), sorted (lead's rule, D-CS1-FB-08)"),
               n_q3_field_population=int(len(fidx)), n_q3_field_sample=int(len(q3_ids)), cut6_any_distance_survivors=int(keep_any.sum()),
               q3_field_file=str((IDS / "cs1_field_q3_sample.npy").relative_to(REPO)), q3_field_file_sha256=sha_file(IDS / "cs1_field_q3_sample.npy"))
    (HERE / "shell_ids.json").write_text(json.dumps(rec, indent=1) + "\n")
    print(json.dumps({k: v for k, v in rec.items() if k.startswith("n_") or k.startswith("comp") or k.startswith("pairs")}, indent=1))
    return 0


def cmd_dr3(a):
    sys.path.insert(0, str(HERE))
    import w2s_nss_ids as W                                 # RangeSource (anonymous byte ranges under /Gaia/gdr4/), W1 reader
    R = W.R
    folder = "Cross_match/Dr3Neighbourhood"
    W.FOLDER["dr3_neighbourhood"] = folder
    comp = np.unique(np.load(IDS / "cs1_components_after_cut6.npy"))
    fq = np.unique(np.load(IDS / "cs1_field_q3_sample.npy"))
    assert not np.isin(fq, comp).any()
    ids = np.union1d(comp, fq)
    d = DATA / "dr3n"; d.mkdir(parents=True, exist_ok=True)
    tl = DATA / "transfer_ledger.json"
    led = json.loads(tl.read_text()) if tl.exists() else {}
    counter = R.ByteCounter(start=0, cap=int(a.cap_gb * 1e9))
    W.DATA = d
    files, lsha = W.get_listing("dr3_neighbourhood", counter)
    cols = ["source_id", "dr3_source_id", "angular_distance", "magnitude_difference"]

    def foot(rel, size):
        src = W.RangeSource(W.BASE + folder + "/" + rel[2:], size, counter)
        rp = R.RemoteParquet(src)
        st = rp.rg_stats("source_id")
        sel = []
        for g, s in enumerate(st):
            if s["min"] is None:
                sel.append(g); continue
            i = np.searchsorted(ids, s["min"])
            if i < len(ids) and ids[i] <= s["max"]:
                sel.append(g)
        nb = 0
        for g in sel:
            rg = rp.md.row_group(g)
            for c in cols:
                nb += rg.column(rp.names.index(c)).total_compressed_size
        return rel, size, sel, nb, rp

    t0 = time.time()
    proj, keep = 0, []
    with ThreadPoolExecutor(max_workers=a.workers) as ex:
        for rel, size, sel, nb, rp in ex.map(lambda x: foot(*x), files):
            proj += nb
            if sel:
                keep.append((rel, size, sel, rp))
    print(f"footers of {len(files)} files read ({counter.n / 1e6:.0f} MB); {len(keep)} files hold candidate row groups; "
          f"projected column bytes {proj / 1e9:.2f} GB ({time.time() - t0:.0f} s)", flush=True)
    rec = dict(files=len(files), files_selected=len(keep), projected_bytes=int(proj), footer_bytes=int(counter.n), listing_sha256=lsha,
               n_ids=int(len(ids)))
    if a.project_only or counter.n + proj > counter.cap:
        rec["read"] = False
        (HERE / "shell_dr3n_projection.json").write_text(json.dumps(rec, indent=1) + "\n")
        print("projection only" if a.project_only else "PROJECTION EXCEEDS THE CAP: not read")
        return 0 if a.project_only else 3

    def read(item):
        rel, size, sel, rp = item
        out = []
        for g in sel:
            t, _ = rp.read_columns(g, cols)
            sid = t.column("source_id").to_numpy(zero_copy_only=False)
            m = np.isin(sid, ids)
            if m.any():
                idx = np.flatnonzero(m)
                out.append({c: t.column(c).to_numpy(zero_copy_only=False)[idx] for c in cols})
        return out

    parts = []
    with ThreadPoolExecutor(max_workers=a.workers) as ex:
        for o in ex.map(read, keep):
            parts.extend(o)
    allr = {c: np.concatenate([p[c] for p in parts]) for c in cols} if parts else {c: np.zeros(0) for c in cols}
    o = np.lexsort((allr["angular_distance"], allr["source_id"]))
    allr = {c: v[o] for c, v in allr.items()}
    role = np.where(np.isin(allr["source_id"], comp), "component", "field")
    p = IDS / "cs1_dr3_neighbourhood.csv"
    with open(p, "w") as f:
        f.write(",".join(cols) + ",role\n")
        for i in range(len(allr["source_id"])):
            f.write(f"{int(allr['source_id'][i])},{int(allr['dr3_source_id'][i])},{allr['angular_distance'][i]!r},{allr['magnitude_difference'][i]!r},{role[i]}\n")
    found = np.unique(allr["source_id"])
    p1 = IDS / "cs1_dr3_ids_for_pm.csv"                      # dr3_source_id, role: every DR3 neighbour of a component or a Q3 field star
    pairs = sorted({(int(x), r) for x, r in zip(allr["dr3_source_id"].tolist(), role.tolist())})
    u3 = np.unique(allr["dr3_source_id"].astype(np.int64))
    with open(p1, "w") as f:
        f.write("dr3_source_id,role\n")
        for x, r in pairs:
            f.write(f"{x},{r}\n")
    rec["n_rows_component"] = sum(1 for _, r in pairs if r == "component"); rec["n_rows_field"] = sum(1 for _, r in pairs if r == "field")
    rec["components_without_dr3_neighbour"] = int(len(comp) - np.isin(comp, found).sum())
    rec["field_without_dr3_neighbour"] = int(len(fq) - np.isin(fq, found).sum())
    led["dr3_neighbourhood"] = int(counter.n)
    tl.write_text(json.dumps(led, indent=1) + "\n")
    rec.update(read=True, bytes=int(counter.n), rows=int(len(allr["source_id"])), components_with_dr3_neighbour=int(len(found)),
               components_without=int(len(ids) - len(found)), csv=str(p.relative_to(REPO)), csv_sha256=sha_file(p),
               csv_bytes=p.stat().st_size, seconds=round(time.time() - t0, 1),
               dr3_ids_csv=str(p1.relative_to(REPO)), dr3_ids_csv_sha256=sha_file(p1), n_dr3_ids=int(len(u3)), dr3_ids_csv_rows=len(pairs),
               dr3_ids_csv_bytes=p1.stat().st_size, n_components=int(len(comp)), n_field_q3=int(len(fq)),
               note="every dr3_neighbourhood row whose DR4 source_id is a component after cut 6 (role component) or a Q3 field-sample star "
                    "(role field); several DR3 neighbours possible; the choice of counterpart is left to the DR3 proper-motion request")
    (HERE / "shell_dr3n.json").write_text(json.dumps(rec, indent=1) + "\n")
    print(json.dumps(rec, indent=1))
    return 0


VET1_SRC = (("gaiadr4.spurious_signal", ("SpuriousSignal", "Main_source/SpuriousSignal"), ["astro_scanangle_sig35", "astro_n_obs"]),
            ("gaiadr4.all_source_rvs", ("All-source/AllSourceRvs",), ["rv_nb_transits", "rv_renormalised_gof", "rv_chisq_pvalue"]))
VET1_COLS = ["gaiadr4.all_source_rvs.rv_nb_transits", "gaiadr4.all_source_rvs.rv_renormalised_gof", "gaiadr4.all_source_rvs.rv_chisq_pvalue",
             "gaiadr4.spurious_signal.astro_scanangle_sig35", "gaiadr4.spurious_signal.astro_n_obs"]


def cmd_vet1(a):
    """VET1's DR4 columns (closure_2026_12_01/VET1_dr4_information_vetoes/vet1_spec_dr4.json: V1 reading R1 from
    gaiadr4.spurious_signal, V2's three columns from gaiadr4.all_source_rvs) for the components after cut 6, from ESA's bulk
    files: footers first (source_id statistics per row group), the projected bytes printed and checked against the cap
    before any data page, then two stages (source_id of the chosen row groups; the other columns only where a component
    is found). At most one row per source_id per table, as vet1_fetch.py requires (else stop). Output in the layout of
    ../_external_data/vet1/dr4/vet1_columns_dr4.csv (empty field = NULL or no row)."""
    sys.path.insert(0, str(HERE))
    import requests
    import w2s_nss_ids as W
    R = W.R
    ids = np.unique(np.load(IDS / "cs1_components_after_cut6.npy"))
    d = DATA / "vet1"; d.mkdir(parents=True, exist_ok=True)
    counter = R.ByteCounter(start=0, cap=int(a.cap_gb * 1e9))
    rec = dict(n_ids=int(len(ids)), cap_bytes=counter.cap, tables={})
    plans = []
    for table, folders, cols in VET1_SRC:
        folder = None
        for fo in folders:
            r = requests.get(W.BASE + fo + "/_data_file_sizes.txt", headers={"User-Agent": W.UA}, timeout=120)
            counter.add(len(r.content))
            if r.status_code == 200:
                folder = fo
                (d / f"{table.split('.')[1]}_data_file_sizes.txt").write_bytes(r.content)
                break
        if folder is None:
            rec["tables"][table] = dict(found=False, tried=list(folders))
            continue
        files = [(l.split("\t")[0], int(l.split("\t")[1])) for l in r.text.splitlines() if l.strip()]

        def foot(x, folder=folder, cols=cols):
            rel_, size = x
            src = W.RangeSource(W.BASE + folder + "/" + rel_[2:], size, counter)
            rp = R.RemoteParquet(src)
            miss = [c for c in ["source_id"] + cols if c not in rp.names]
            if miss:
                raise SystemExit(f"B4 STOP {table} {rel_}: absent {miss}")
            st = rp.rg_stats("source_id")
            sel = []
            for g, s in enumerate(st):
                if s["min"] is None:
                    sel.append(g); continue
                i = np.searchsorted(ids, s["min"])
                if i < len(ids) and ids[i] <= s["max"]:
                    sel.append(g)
            b1 = sum(rp.md.row_group(g).column(rp.names.index("source_id")).total_compressed_size for g in sel)
            b2 = sum(rp.md.row_group(g).column(rp.names.index(c)).total_compressed_size for g in sel for c in cols)
            return rel_, sel, b1, b2, rp, {c: str(rp.schema.field(c).type) for c in cols}
        with ThreadPoolExecutor(max_workers=a.workers) as ex:
            res = list(ex.map(foot, files))
        b1 = sum(x[2] for x in res); b2 = sum(x[3] for x in res)
        types = sorted({json.dumps(x[5], sort_keys=True) for x in res})
        rec["tables"][table] = dict(found=True, folder=folder, files=len(files), files_selected=sum(1 for x in res if x[1]),
                                    projected_stage1_bytes=int(b1), projected_stage2_upper_bytes=int(b2), types=[json.loads(x) for x in types])
        plans.append((table, cols, [x for x in res if x[1]]))
        print(f"{table}: {folder}, {len(files)} files, {rec['tables'][table]['files_selected']} with candidate row groups; projected "
              f"{b1 / 1e9:.2f} GB (ids) + at most {b2 / 1e9:.2f} GB (columns); footers so far {counter.n / 1e9:.2f} GB", flush=True)
    proj = counter.n + sum(t_["projected_stage1_bytes"] + t_["projected_stage2_upper_bytes"] for t_ in rec["tables"].values() if t_.get("found"))
    rec["projected_total_bytes"] = int(proj)
    if a.project_only or proj > counter.cap or any(not t_.get("found") for t_ in rec["tables"].values()):
        rec["read"] = False
        rec["why_not"] = ("projection only" if a.project_only else ("a table was not found" if any(not t_.get("found") for t_ in rec["tables"].values())
                                                                     else "the projection exceeds the cap"))
        (HERE / "shell_vet1.json").write_text(json.dumps(rec, indent=1) + "\n")
        print("NOT READ:", rec["why_not"])
        return 0 if a.project_only else 3
    got = {}
    for table, cols, items in plans:
        def rd(item, cols=cols):
            rel_, sel, _, _, rp, _ = item
            out = []
            for g in sel:
                t1, _ = rp.read_columns(g, ["source_id"])
                sid = t1.column("source_id").to_numpy(zero_copy_only=False)
                m = np.isin(sid, ids)
                if not m.any():
                    continue
                t2, _ = rp.read_columns(g, cols)
                idx = np.flatnonzero(m)
                row = {"source_id": sid[idx]}
                for c in cols:
                    col = t2.column(c).combine_chunks()
                    row[c] = [None if v is None else v for v in col.take(idx).to_pylist()]
                out.append(row)
            return out
        parts = []
        with ThreadPoolExecutor(max_workers=a.workers) as ex:
            for o in ex.map(rd, items):
                parts.extend(o)
        sid = np.concatenate([p_["source_id"] for p_ in parts]) if parts else np.zeros(0, np.int64)
        u, c_ = np.unique(sid, return_counts=True)
        if (c_ > 1).any():
            raise SystemExit(f"STOP: duplicate rows per source_id in {table} ({int((c_ > 1).sum())} stars)")
        vals = {}
        for p_ in parts:
            for i, s in enumerate(p_["source_id"].tolist()):
                vals[s] = {f"{table}.{c}": p_[c][i] for c in cols}
        got[table] = vals
        rec["tables"][table]["rows_found"] = int(len(vals))
    p = IDS / "cs1_vet1_columns.csv"
    with open(p, "w") as f:
        f.write("source_id," + ",".join(VET1_COLS) + "\n")
        for s in ids.tolist():
            r = {}
            for table in got:
                r.update(got[table].get(s, {}))
            f.write(str(s) + "," + ",".join("" if r.get(c) is None else repr(r[c]) if isinstance(r[c], float) else str(r[c]) for c in VET1_COLS) + "\n")
    tl = DATA / "transfer_ledger.json"
    led = json.loads(tl.read_text()) if tl.exists() else {}
    led["vet1"] = int(counter.n); tl.write_text(json.dumps(led, indent=1) + "\n")
    rec.update(read=True, bytes=int(counter.n), csv=str(p.relative_to(REPO)), csv_sha256=sha_file(p), csv_rows=int(len(ids)),
               note="one row per component after cut 6; an empty field is NULL or no row in that table (VET1: never a veto)")
    (HERE / "shell_vet1.json").write_text(json.dumps(rec, indent=1) + "\n")
    print(json.dumps({k: v for k, v in rec.items() if k != "tables"}, indent=1))
    return 0


def main():
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="cmd", required=True)
    sp.add_parser("transport")
    sp.add_parser("ids")
    d = sp.add_parser("dr3"); d.add_argument("--project-only", action="store_true"); d.add_argument("--workers", type=int, default=2)
    d.add_argument("--cap-gb", type=float, default=30.0)
    v = sp.add_parser("vet1"); v.add_argument("--project-only", action="store_true"); v.add_argument("--workers", type=int, default=4)
    v.add_argument("--cap-gb", type=float, default=40.0)
    a = ap.parse_args()
    return {"transport": cmd_transport, "ids": cmd_ids, "dr3": cmd_dr3, "vet1": cmd_vet1}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
