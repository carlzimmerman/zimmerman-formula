#!/usr/bin/env python3
"""DR4CS1 fetch-and-build lane: the release chain's final-catalogue step (G6 candidates, G8 final, rungs) on a side root,
by import-and-wrap of the frozen driver and builder. No frozen file is edited.

  python3 -B .../fetch_build/cs1fb_build.py e0 [--shell-edges LO,HI] [--tag T]       gate E0 on the 12-02 inputs
  python3 -B .../fetch_build/cs1fb_build.py shell-candidates ...                     G6 analogue on the shell (later)
  python3 -B .../fetch_build/cs1fb_build.py shell-final ...                          G8 analogue on the shell (later)

What the wrapper does, in this order (BUILD_PLAN section 1.8):
  1. imports DP6's a17_cut12 (which imports the frozen build_catalog) and the frozen dry_run_driver; D.init(allow_network=True)
     as the 12-02 run did (`--allow-network --corr-transport sync`), then installs its OWN socket guard (every connection
     raises): the correlation cache covers every id, so no query is ever made;
  2. if --shell-edges is given, replaces exactly one line of the frozen frozen_cuts source text,
         -        "d<250": dist < 250,
         +        "LO<=d<HI": (dist >= LO) & (dist < HI),
     registers the patched source in linecache (refuses unless the line is found exactly once) and puts the function into
     the builder module, BEFORE a17_cut12.install(), so A17's cut-12 patch (and DP1's NSS-off patch) compose on top;
  3. a17_cut12.install(<manifest>, "A17_primary");
  4. D.REPO = the side root (the driver builds its extract folder from it); D.run(...) returns the CSV bytes in memory;
  5. the CSV is split at once (seal_split) into the non-velocity catalogue and the sealed velocity column, and the sha256
     of the full CSV and of both parts is printed. Nothing of a velocity column is printed.

kappa = 1/2 FITTED; footings never pooled; adopts nothing; says nothing about any theory.
"""
import sys
sys.dont_write_bytecode = True
import argparse, hashlib, inspect, json, linecache, os, shutil, socket, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
PREP = REPO / "prep_2026" / "gaia_dr4_prep"
DP6 = REPO / "dr4_push_2026_11_05" / "DP6_cut12_wiring"
REL = REPO / "dr4_push_2026_11_05" / "DP3_release_day" / "release_2026_12_02"
LIVE = REPO / "real_research" / "data" / "widebinaries" / "dr4_extract"
DATA = REPO / "real_research" / "data" / "widebinaries" / "dr4cs1_shell"
SUB = Path("real_research") / "data" / "widebinaries" / "dr4_extract"
REF_SHA_1202 = "43badf73ec687097dc86704e1d50af59937986f01d47ffe19eec28b4a04727b3"
REF_SHA_1202_RUNG = "9a08aec8fe6d32f35b2eb8eccc01868d9d6e61e914a08f79c3d542012622dec7"   # nss_off_rung_dr4.csv (G11, 7,909 pairs)
SHELL_OLD = '        "d<250": dist < 250,\n'
SHELL_FILE = "<dr4cs1 shell frozen_cuts>"
SEALED_COLS = ("v_perp_kms",)          # the builder's table: only v_perp_kms carries a velocity (BUILD_PLAN 2 item 6; D-CS1-02)


def rel(p):
    p = Path(p).resolve()
    try:
        return str(p.relative_to(REPO))
    except ValueError:
        return p.name


def sha_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


class NoNetwork(RuntimeError):
    pass


def install_guard():
    def _blocked(*a, **k):
        raise NoNetwork("network blocked by the DR4CS1 build wrapper")
    socket.socket.connect = socket.socket.connect_ex = socket.create_connection = socket.getaddrinfo = _blocked


def import_chain():
    for p in (DP6, PREP / "catalog_builder", PREP, PREP / "dr4_ready_1"):
        if str(p) not in sys.path:
            sys.path.insert(0, str(p))
    import a17_cut12 as A                       # imports the frozen build_catalog (read-only)
    import dry_run_driver as D
    D.init(allow_network=True)                  # as on 12-02 (--allow-network); no guard from the driver ...
    install_guard()                             # ... the wrapper's own guard instead (no query can be made)
    assert D.B is A.B, "the driver and A17 must share one builder module object"
    return A, D, D.B


def shell_line(lo, hi):
    return f'        "{lo}<=d<{hi}": (dist >= {lo}) & (dist < {hi}),\n'


def install_shell(B, lo, hi):
    """one source line of the frozen frozen_cuts replaced; refuses unless found exactly once."""
    src = inspect.getsource(B.frozen_cuts)
    if src.count(SHELL_OLD) != 1:
        raise RuntimeError("the frozen distance line is not found exactly once: refusing to patch")
    new = src.replace(SHELL_OLD, shell_line(lo, hi))
    linecache.cache[SHELL_FILE] = (len(new), None, new.splitlines(True), SHELL_FILE)
    exec(compile(new, SHELL_FILE, "exec"), B.__dict__)
    assert inspect.getsource(B.frozen_cuts) == new
    return hashlib.sha256(new.encode()).hexdigest()


def seal_split(csv_bytes, sealed_cols=SEALED_COLS):
    """split the driver's CSV (numeric fields only, no quoting) into (open bytes, sealed bytes) and prove the split
    is lossless by rebuilding the original bytes. Prints nothing of the sealed values."""
    lines = csv_bytes.decode().split("\n")
    assert lines[-1] == "" and all('"' not in x for x in lines), "unexpected CSV form"
    head = lines[0].rstrip("\r").split(",")
    eol = "\r\n" if lines[0].endswith("\r") else "\n"
    sc = [head.index(c) for c in sealed_cols]
    i1, i2 = head.index("source_id1"), head.index("source_id2")
    open_rows, seal_rows = [], []
    for ln in lines[:-1]:
        f = ln.rstrip("\r").split(",")
        assert len(f) == len(head)
        open_rows.append(",".join(x for k, x in enumerate(f) if k not in sc))
        seal_rows.append(",".join([f[i1], f[i2]] + [f[k] for k in sc]))
    ob = (eol.join(open_rows) + eol).encode()
    sb = (eol.join(seal_rows) + eol).encode()
    # lossless: rebuild
    orows, srows = ob.decode().split(eol)[:-1], sb.decode().split(eol)[:-1]
    rebuilt = []
    for o, s in zip(orows, srows):
        of, sf = o.split(","), s.split(",")
        full, oi = [], 0
        for k in range(len(head)):
            if k in sc:
                full.append(sf[2 + sc.index(k)])
            else:
                full.append(of[oi]); oi += 1
        rebuilt.append(",".join(full))
    assert (eol.join(rebuilt) + eol).encode() == csv_bytes, "the seal split is not lossless"
    return ob, sb


def write_parts(csv_bytes, open_path, sealed_path):
    ob, sb = seal_split(csv_bytes)
    open_path.parent.mkdir(parents=True, exist_ok=True)
    sealed_path.parent.mkdir(parents=True, exist_ok=True)
    for p, b in ((open_path, ob), (sealed_path, sb)):
        if p.exists():
            os.chmod(p, 0o644)
        p.write_bytes(b)
    os.chmod(sealed_path, 0o444)
    return dict(full_sha256=hashlib.sha256(csv_bytes).hexdigest(), open_sha256=hashlib.sha256(ob).hexdigest(),
                sealed_sha256=hashlib.sha256(sb).hexdigest(), open_path=rel(open_path), sealed_path=rel(sealed_path),
                n_pairs=csv_bytes.count(b"\n") - 1)


def cones_from_manifest(path):
    if str(PREP / "dr4_ready_1") not in sys.path:      # cmd_final calls this before import_chain() sets the path
        sys.path.insert(0, str(PREP / "dr4_ready_1"))
    import cones_cut13
    entries = json.loads(Path(path).read_text())
    inc = [e for e in entries if e.get("include") is True]
    return cones_cut13.ConeTable.from_files([(e["neighbours"], e["pairs"]) for e in inc]), dict(
        path=rel(path), sha256=sha_file(path), included=[e["table"] for e in inc],
        left_out=[e["table"] for e in entries if e.get("include") is not True])


def make_e0_side(root):
    ext = root / SUB
    ext.mkdir(parents=True, exist_ok=True)
    for f in ("stage_A.npz", "AV_sfd98.npz"):
        if not (ext / f).exists():
            (ext / f).symlink_to(LIVE / f)
    src = REL / "stage_G_corr_primary_before_G11S_prefetch.npz"     # the cache as the G8 run read it (14:33 UTC)
    if not (ext / "stage_G_corr_primary.npz").exists():
        shutil.copyfile(src, ext / "stage_G_corr_primary.npz")
    return ext


def cmd_e0(a):
    t0 = time.time()
    os.chdir(REPO)
    A, D, B = import_chain()
    shell_sha = None
    if a.shell_edges:
        lo, hi = (int(x) for x in a.shell_edges.split(","))
        shell_sha = install_shell(B, lo, hi)
    A.install(str(REL / "manifest_dr4.json"), "A17_primary")
    root = DATA / f"e0_side{('_' + a.tag) if a.tag else ''}"
    ext = make_e0_side(root)
    D.REPO = root
    assert D.extract_dir("dr4", "primary").resolve() == ext.resolve() != LIVE.resolve()
    cones, nm = cones_from_manifest(REL / "neighbours_manifest_dr4.json")
    stage_dir = REPO / "real_research/data/widebinaries/dr4_extract_bulk/sf1/dr4_run" / SUB
    manifest = json.loads((REL / "manifest_dr4.json").read_text())
    ref = REF_SHA_1202
    if a.rung:                                    # DP1's rung_build as G11 ran it (cones-literal, extract fallback, sync)
        sys.path.insert(0, str(REPO / "dr4_push_2026_11_05" / "DP1_nss_off_rung"))
        import nss_off_rung as NR
        assert NR.D is D
        csv_bytes, report = NR.rung_build(True, 30, "dr4", "primary", "cones-literal", manifest, True, seed_offset=a.seed_offset, stage_dir=stage_dir,
                                          cones=cones, missing_cones="extract-fallback", corr_transport="sync")
        ref = REF_SHA_1202_RUNG
    else:
        csv_bytes, report = D.run("dr4", "primary", "cones-literal", manifest, True, seed_offset=a.seed_offset, stage_dir=stage_dir, cones=cones,
                                  missing_cones="error", dump_candidates=None, corr_transport="sync")
    if a.seed_offset:                             # reference: the 12-02 G11S per-k part (DP7's base_k / rung_k builds)
        part = json.loads((REL / "G11S_seed_mean" / "parts" / f"dp7_dr4_k{a.seed_offset:02d}.json").read_text())
        ref = part["rung" if a.rung else "base"]["sha256"]
    report["neighbours_manifest"] = nm
    parts = write_parts(csv_bytes, root / "e0_open.csv", root / "sealed" / "e0_sealed_v_perp.csv")
    rec = dict(gate="E0 wrapper equivalence on the 12-02 inputs" + (" (NSS-off rung, DP1 rung_build)" if a.rung else "") + (f" seed offset {a.seed_offset}" if a.seed_offset else ""),
               shell_patch=(a.shell_edges or "OFF"),
               shell_patched_source_sha256=shell_sha, reference_sha256=ref,
               sha256=report["sha256"], n_pairs=report["n_pairs"], equal_to_reference=report["sha256"] == ref,
               cut_flow=report["cut_flow"], correlations=report["correlations"], cut13_cones=report.get("cut13_cones"),
               a17=dict(reading=A._STATE["reading"], n_rejected=(A.last_report() or {}).get("n_rejected")),
               seal_split=parts, seconds=round(time.time() - t0, 1),
               inputs=dict(stage_A=rel(LIVE / "stage_A.npz"), stage_F_dir=rel(stage_dir),
                           corr_cache="release_2026_12_02/stage_G_corr_primary_before_G11S_prefetch.npz (copied)",
                           manifest=rel(REL / "manifest_dr4.json")))
    rec["word"] = "WRAPPER EQUIVALENT" if rec["equal_to_reference"] else "WRAPPER DIFFERS"
    out = HERE / f"e0{('_' + a.tag) if a.tag else ''}.json"
    out.write_text(json.dumps(rec, indent=1, default=str) + "\n")
    print(json.dumps({k: rec[k] for k in ("gate", "shell_patch", "sha256", "n_pairs", "equal_to_reference", "word", "seconds")}, indent=1))
    return 0 if rec["equal_to_reference"] else 2


# ====================================================================== the shell build (after the three gates)
SROOT = DATA / "side"                                   # the shell's side root
SEXT = SROOT / SUB                                      # chunks, sigma18, extras, stage A-D, A_V, correlation cache
SE_DIR = DATA / "stage_E"                               # per-realisation stage E
SF_DIR = DATA / "stage_F"                               # stage F (the driver's --stage-dir)
SHELL_MANIFEST = DATA / "manifest_cs1_shell.json"       # release manifest copy with the W2 id files
NM_SHELL = DATA / "neighbours_manifest_cs1_shell.json"
CAT = DATA / "catalogue"
SEALED = DATA / "sealed"
LO, HI = 250, 500


def gates_ok():
    out = {}
    e0 = json.loads((HERE / "e0.json").read_text()) if (HERE / "e0.json").exists() else {}
    out["E0"] = e0.get("word")
    k = json.loads((HERE / "e_kde_gate.json").read_text()) if (HERE / "e_kde_gate.json").exists() else {}
    out["E-KDE"] = (k.get("gate") or {}).get("word")
    kr = json.loads((HERE / "e_kde_gate_reworded.json").read_text()) if (HERE / "e_kde_gate_reworded.json").exists() else {}
    out["E-KDE re-worded (OWNER_DECISION_2026-12-03b)"] = kr.get("word")
    s = json.loads((HERE / "e_stage_e_gate.json").read_text()) if (HERE / "e_stage_e_gate.json").exists() else {}
    out["E-stageE"] = s.get("word")
    kde_ok = (out["E-KDE"] == "CHUNKED ROUTE WITHIN TOLERANCE"
              or out["E-KDE re-worded (OWNER_DECISION_2026-12-03b)"] == "CHUNKED ROUTE PASSES THE RE-WORDED GATE")
    ok = out["E0"] == "WRAPPER EQUIVALENT" and kde_ok and out["E-stageE"] == "STAGE E PER REALISATION IDENTICAL"
    return ok, out


def require_gates():
    ok, out = gates_ok()
    if not ok:
        raise SystemExit(f"REFUSED: the gates have not all passed: {out}")
    return out


def cmd_stage_abcd(a):
    """the builder's main() lines 537-564 (stages A-D through BC.cached) on the shell's side root."""
    g = require_gates()
    man = json.loads((SEXT / "manifest_dr4_bulk.json").read_text())
    assert man["bulk"]["complete"] is True, "the W1-shell extract is not complete"
    import signal
    signal.signal(signal.SIGTERM, on_term)
    for p in (PREP / "catalog_builder", PREP):
        sys.path.insert(0, str(p))
    import build_catalog as BC
    install_guard()
    BC.NPROC = a.nproc
    BC.REPO = SROOT
    t0 = time.time()
    rec = dict(step="stage A-D on the shell extract (builder main() lines 537-564, BC.cached)", gates=g, nproc=a.nproc, times={})
    t = time.time()
    S = BC.cached(SEXT / "stage_A.npz", False, lambda: BC.stage_a(SEXT, range(12)))
    rec["n_sources"] = int(len(S["ra"])); rec["times"]["A"] = round(time.time() - t, 1)
    print(f"[A] {rec['n_sources']:,} sources", flush=True)
    t = time.time()
    B = BC.cached(SEXT / "stage_B.npz", False, lambda: {"n_nbr": BC.stage_b(S)})
    keep = np.flatnonzero(B["n_nbr"] <= 30)
    rec["n_uncrowded"] = int(len(keep)); rec["times"]["B"] = round(time.time() - t, 1)
    print(f"[B] {len(keep):,} stars with <= 30 neighbours", flush=True)
    t = time.time()
    C = BC.cached(SEXT / "stage_C.npz", False, lambda: dict(zip(("a", "b", "th"), BC.orient(S, *BC.pair_search(S, keep)))))
    rec["n_initial_pairs"] = int(len(C["a"])); rec["times"]["C"] = round(time.time() - t, 1)
    print(f"[C] {rec['n_initial_pairs']:,} initial candidate pairs", flush=True)
    t = time.time()

    def _d():
        th_of = {(x, y): t_ for x, y, t_ in zip(C["a"].tolist(), C["b"].tolist(), C["th"].tolist())}
        a_, b_ = BC.remove_triples(C["a"], C["b"])
        a_, b_, _ = BC.remove_clusters(S, a_, b_)
        th = np.array([th_of[(x, y)] for x, y in zip(a_.tolist(), b_.tolist())])
        return {"a": a_, "b": b_, "th": th}
    D_ = BC.cached(SEXT / "stage_D.npz", False, _d)
    rec["n_clean_pairs"] = int(len(D_["a"])); rec["times"]["D"] = round(time.time() - t, 1)
    print(f"[D] {rec['n_clean_pairs']:,} cleaned candidate pairs", flush=True)
    rec["sha256"] = {f: sha_file(SEXT / f) for f in ("stage_A.npz", "stage_B.npz", "stage_C.npz", "stage_D.npz")}
    rec["seconds"] = round(time.time() - t0, 1)
    (HERE / "shell_stage_abcd.json").write_text(json.dumps(rec, indent=1) + "\n")
    return 0


MAINPID = os.getpid()


def on_term(signum, frame):
    if os.getpid() != MAINPID:            # a pool worker being terminated by its pool
        os._exit(0)
    raise SystemExit("SIGTERM: stopped; finished files stay (resumable)")


def cmd_corr_cache(a):
    """stage G's correlation cache from the W1-shell extract (float32, the archive's type), for every needed star of
    stage F (a superset of every star the error cut can reach); the driver's sync path then finds every id cached and
    makes no query. Offline check: equal to the 12-02 archive cache for every star of it."""
    require_gates()
    z = np.load(SEXT / "corr_extract.npz")
    sid = z["source_id"]
    need = np.load(SF_DIR / "sf1_needed_star_ids.npy")
    pos = np.searchsorted(sid, need)
    assert (pos < len(sid)).all() and np.array_equal(sid[pos], need), "a needed star is missing from the bulk correlations"
    for c in ("parallax_pmra_corr", "parallax_pmdec_corr"):
        assert z[c + "_valid"][pos].all(), f"a NULL {c} among the needed stars"
    out = {"source_id": need.astype(np.int64), "parallax_pmra_corr": z["parallax_pmra_corr"][pos].astype(np.float32),
           "parallax_pmdec_corr": z["parallax_pmdec_corr"][pos].astype(np.float32)}
    np.savez(SEXT / "stage_G_corr_primary.npz", **out)
    chk = {}
    for name, f in (("archive_cache_G8_14:33", REL / "stage_G_corr_primary_before_G11S_prefetch.npz"),
                    ("archive_cache_after_G11S", LIVE / "stage_G_corr_primary.npz")):
        r = np.load(f)
        p = np.searchsorted(sid, r["source_id"])
        inb = (p < len(sid)) & (sid[np.minimum(p, len(sid) - 1)] == r["source_id"])
        # NaN in both (a NULL correlation in the archive and in bulk) counts as equal; a value against a NaN does not
        eq = {c: int(((z[c][p[inb]].astype(np.float64) == r[c][inb].astype(np.float64))
                      | (np.isnan(z[c][p[inb]].astype(np.float64)) & np.isnan(r[c][inb].astype(np.float64)))).sum())
              for c in ("parallax_pmra_corr", "parallax_pmdec_corr")}
        chk[name] = dict(stars=int(len(r["source_id"])), found_in_bulk=int(inb.sum()), equal=eq, dtype=str(r["parallax_pmra_corr"].dtype))
    rec = dict(step="stage-G correlation cache from the bulk extract", n_stars=int(len(need)), sha256=sha_file(SEXT / "stage_G_corr_primary.npz"),
               check_against_1202_archive=chk)
    (HERE / "shell_corr_cache.json").write_text(json.dumps(rec, indent=1) + "\n")
    print(json.dumps(rec, indent=1))
    ok = all(v["found_in_bulk"] == v["stars"] and all(n == v["stars"] for n in v["equal"].values()) for v in chk.values())
    return 0 if ok else 2


_CHAIN = {}


def chain(manifest_path):
    """import and patch once per process: guard, shell line, A17 (shell id files), side root, DP1's rung module."""
    if not _CHAIN:
        A, D, B = import_chain()
        shell_sha = install_shell(B, LO, HI)
        A.install(str(manifest_path), "A17_primary")
        D.REPO = SROOT
        assert D.extract_dir("dr4", "primary").resolve() == SEXT.resolve()
        sys.path.insert(0, str(REPO / "dr4_push_2026_11_05" / "DP1_nss_off_rung"))
        import nss_off_rung as NR
        assert NR.D is D and NR.D.B is B
        _CHAIN.update(A=A, D=D, B=B, NR=NR, shell_sha=shell_sha, manifest=json.loads(Path(manifest_path).read_text()))
    return _CHAIN


def _driver(manifest_path, cut13, cones, stage_dir, dump=None, missing="error", rung=False, seed_offset=0):
    c = chain(manifest_path)
    A, D = c["A"], c["D"]
    if rung:
        csv_bytes, report = c["NR"].rung_build(True, 30, "dr4", "primary", cut13, c["manifest"], True, seed_offset=seed_offset, stage_dir=stage_dir,
                                               cones=cones, missing_cones=missing, corr_transport="sync")
    else:
        csv_bytes, report = D.run("dr4", "primary", cut13, c["manifest"], True, seed_offset=seed_offset, stage_dir=stage_dir, cones=cones,
                                  missing_cones=missing, dump_candidates=dump, corr_transport="sync")
    report["shell_patched_source_sha256"] = c["shell_sha"]
    report["a17"] = dict(reading=A._STATE["reading"], n_rejected=(A.last_report() or {}).get("n_rejected"))
    return csv_bytes, report


def cmd_candidates(a):
    """G6 analogue: the driver with the builder's own cut 13 and --dump-candidates (the pairs that reach cut 13). The CSV
    it returns is discarded (never written); only counts are kept."""
    require_gates()
    os.chdir(REPO)
    t0 = time.time()
    out = DATA / "candidates_cs1_shell.csv"
    csv_bytes, report = _driver(SHELL_MANIFEST, "extract-builder", None, SF_DIR, dump=str(out))
    n = sum(1 for _ in open(out)) - 1
    rec = dict(step="G6 analogue: pairs reaching cut 13 (shell)", candidates_csv=rel(out), candidates_sha256=sha_file(out), n_candidates=n,
               cut_flow_extract_builder=report["cut_flow"], correlations=report["correlations"], a17=report["a17"],
               shell_patched_source_sha256=report["shell_patched_source_sha256"], seconds=round(time.time() - t0, 1),
               note="the extract-builder CSV of this run is discarded unread; only counts are kept")
    del csv_bytes
    (HERE / "shell_candidates.json").write_text(json.dumps(rec, indent=1, default=str) + "\n")
    print(json.dumps({k: rec[k] for k in ("n_candidates", "candidates_sha256", "seconds")}, indent=1))
    return 0


def seal_with_sibling_or_own(csv_bytes, open_path, sealed_path):
    """the sibling's cs1_seal.seal (criteria section 7; D-CS1-02) when it exists, else the own minimal split. The full CSV is
    kept only inside the sealed folder (read-only), for the single unsealing at S8; nothing of it is printed."""
    SEALED.mkdir(parents=True, exist_ok=True)
    open_path.parent.mkdir(parents=True, exist_ok=True)
    sib = HERE.parent / "cs1_seal.py"
    if sib.exists():
        import importlib.util, contextlib, io as _io
        spec = importlib.util.spec_from_file_location("cs1_seal", sib)
        m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
        full = SEALED / (sealed_path.name.replace("_sealed_velocity.csv", "") + "_FULL_sealed.csv")
        for q in (full, sealed_path):
            if q.exists():
                os.chmod(q, 0o644)
        full.write_bytes(csv_bytes)
        buf = _io.StringIO()
        with contextlib.redirect_stdout(buf):
            sealed_cols, open_cols = m.seal(str(full), str(sealed_path), str(open_path))
        for q in (full, sealed_path):
            os.chmod(q, 0o444)
        n = csv_bytes.count(b"\n") - 1
        assert sum(1 for _ in open(open_path)) - 1 == n
        return dict(sealer="cs1_seal.py (sibling) seal()", sealer_sha256=sha_file(sib), full_sha256=hashlib.sha256(csv_bytes).hexdigest(),
                    full_path=rel(full), open_sha256=sha_file(open_path), sealed_sha256=sha_file(sealed_path), open_path=rel(open_path),
                    sealed_path=rel(sealed_path), n_pairs=n, sealed_columns=sealed_cols, open_columns=open_cols)
    r = write_parts(csv_bytes, open_path, sealed_path)
    r["sealer"] = "cs1fb_build.seal_split (own minimal sealer; cs1_seal.py absent)"
    return r


def cmd_final(a):
    """G8 analogue: the final shell catalogue (cut 13 on the W3 cones, literal), sealed at once."""
    require_gates()
    os.chdir(REPO)
    import signal
    signal.signal(signal.SIGTERM, on_term)
    cones, nm = cones_from_manifest(NM_SHELL)
    if a.seeds:
        for k in range(1, a.seeds + 1):
            for rung in (False, True):
                name = ("nss_off_rung_cs1_shell" if rung else "wide_binaries_cs1_shell") + f"_seed_k{k}"
                if (HERE / "seeds" / f"{name}.json").exists():
                    continue
                one_final(rung, "extract-fallback" if rung else "error", k, cones, nm, HERE / "seeds")
                print(f"seed k={k} {'rung' if rung else 'base'} built and sealed", flush=True)
        return 0
    return one_final(a.rung, a.missing_cones, a.seed_offset, cones, nm, HERE)


def one_final(rung, missing, seed_offset, cones, nm, jdir):
    t0 = time.time()
    tag = "seed_k%d" % seed_offset if seed_offset else ""
    csv_bytes, report = _driver(SHELL_MANIFEST, "cones-literal", cones, SF_DIR, missing=missing, rung=rung, seed_offset=seed_offset)
    name = ("nss_off_rung_cs1_shell" if rung else "wide_binaries_cs1_shell") + (f"_{tag}" if tag else "")
    parts = seal_with_sibling_or_own(csv_bytes, CAT / f"{name}_open.csv", SEALED / f"{name}_sealed_velocity.csv")
    del csv_bytes
    rep = {k: v for k, v in report.items() if k != "sha256"}
    rec = dict(step=("NSS-off rung" if rung else "G8 analogue: final shell catalogue"), seed_offset=seed_offset, neighbours_manifest=nm,
               seal=parts, report=rep, seconds=round(time.time() - t0, 1))
    if not rung and not seed_offset:
        n = parts["n_pairs"]
        rec["G_count"] = dict(n_pairs=n, planning_count=16509, ratio=round(n / 16509, 4), within_factor_2=bool(16509 / 2 <= n <= 2 * 16509))
    jdir.mkdir(parents=True, exist_ok=True)
    outj = jdir / f"{name}.json"
    outj.write_text(json.dumps(rec, indent=1, default=str) + "\n")
    print(json.dumps(dict(name=name, n_pairs=parts["n_pairs"], full_sha256=parts["full_sha256"], open_sha256=parts["open_sha256"],
                          sealed_sha256=parts["sealed_sha256"], G_count=rec.get("G_count"), seconds=rec["seconds"]), indent=1))
    return 0


def cmd_ladder(a):
    """the two ladder rungs that are filters of the final catalogue (dp3_sigma_sys.py lines 77-78: R_chance < 0.001;
    3.0 <= sep_kAU < 20.0), applied to the open file and, with the same row mask, to the sealed file (never read as values:
    its lines are carried by position after the pair ids are checked equal)."""
    name = "wide_binaries_cs1_shell"
    o = (CAT / f"{name}_open.csv").read_text().splitlines(True)
    s = (SEALED / f"{name}_sealed_velocity.csv").read_text().splitlines(True)
    ho, hs = o[0].rstrip("\r\n").split(","), s[0].rstrip("\r\n").split(",")
    io1, io2, ir, isp = ho.index("source_id1"), ho.index("source_id2"), ho.index("R_chance"), ho.index("sep_kAU")
    assert len(o) == len(s) and hs[:2] == ["source_id1", "source_id2"]
    out = {}
    for tag, keep in (("R_chance_lt_0p001", lambda f: float(f[ir]) < 0.001), ("sep_3_20_kAU", lambda f: 3.0 <= float(f[isp]) < 20.0)):
        oo, ss = [o[0]], [s[0]]
        for lo, ls in zip(o[1:], s[1:]):
            fo, fs = lo.rstrip("\r\n").split(","), ls.split(",", 2)
            assert fo[io1] == fs[0] and fo[io2] == fs[1]
            if keep(fo):
                oo.append(lo); ss.append(ls)
        po, ps = CAT / f"ladder_{tag}_open.csv", SEALED / f"ladder_{tag}_sealed_velocity.csv"
        po.write_text("".join(oo))
        if ps.exists():
            os.chmod(ps, 0o644)
        ps.write_text("".join(ss)); os.chmod(ps, 0o444)
        out[tag] = dict(n_pairs=len(oo) - 1, open=rel(po), open_sha256=sha_file(po), sealed=rel(ps), sealed_sha256=sha_file(ps))
    (HERE / "shell_ladder_rungs.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))
    return 0


def main():
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="cmd", required=True)
    e = sp.add_parser("e0")
    e.add_argument("--shell-edges", default=None)
    e.add_argument("--tag", default="")
    e.add_argument("--rung", action="store_true")
    e.add_argument("--seed-offset", type=int, default=0)
    s = sp.add_parser("stage-abcd"); s.add_argument("--nproc", type=int, default=4)
    sp.add_parser("corr-cache")
    sp.add_parser("candidates")
    f = sp.add_parser("final")
    f.add_argument("--rung", action="store_true", help="the NSS-off rung (DP1 rung_build(True, 30))")
    f.add_argument("--missing-cones", default="error", choices=("error", "extract-fallback"))
    f.add_argument("--seed-offset", type=int, default=0)
    f.add_argument("--seeds", type=int, default=0, help="K: build base_k and rung_k for k = 1..K (DP7's per-k builds), sealed, no fit")
    sp.add_parser("gates")
    sp.add_parser("ladder")
    a = ap.parse_args()
    if a.cmd == "e0":
        return cmd_e0(a)
    if a.cmd == "stage-abcd":
        return cmd_stage_abcd(a)
    if a.cmd == "corr-cache":
        return cmd_corr_cache(a)
    if a.cmd == "candidates":
        return cmd_candidates(a)
    if a.cmd == "final":
        return cmd_final(a)
    if a.cmd == "ladder":
        return cmd_ladder(a)
    if a.cmd == "gates":
        print(gates_ok())


if __name__ == "__main__":
    sys.exit(main())
