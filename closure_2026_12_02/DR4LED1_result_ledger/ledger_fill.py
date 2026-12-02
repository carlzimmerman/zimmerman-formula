#!/usr/bin/env python3
"""DR4LED1 ledger filler: relays every registered Gaia DR4 row of TASKS.md (75, in ranked order) from the scorers' own
output files into LEDGER_<tag>.md and LEDGER_<tag>.json, with the frozen label vocabulary and the fixed sentences of
ledger_spec.json. It computes no statistic, derives no label, never pools the two footings and writes no word that is
not in a source file or in the spec. Standard library only; no module of the record is imported; sockets are disabled.

  python3 -I -B ledger_fill.py --spec ledger_spec.json --results <folder> --rel dr4|dr3 --tag <TAG> --out-dir <folder>
        [--r-json F] [--g14-out F] [--branch-out F] [--stopped-out F] [--vet1-out F]
        [--mwb1-out F] [--lfl1-out F] [--mwb1-random-out F] [--lfl1-random-out F]
        [--sb1-json F] [--sb1-out F] [--sb1-single-out F] [--spm1-report F] [--smf1-json F]

Row states: FILLED, WAITING (a source file absent), BY HAND (no script produces it), STATUS ONLY (nothing to compute),
PARSE FAILED (a source present, its key or line missing), VOCAB FAIL (a label word outside the spec's verbatim list).
Exit 0 if no row is PARSE FAILED or VOCAB FAIL; 1 otherwise; 2 on a usage error or a refused output folder.
kappa = 1/2 FITTED; footings never pooled; DR3 numbers are code-path tests, never results.
"""
import socket


def _no_network(*a, **k):
    raise RuntimeError("DR4LED1: network disabled")


socket.socket = _no_network
socket.create_connection = _no_network
socket.getaddrinfo = _no_network

import argparse, json, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
RELEASE_DIR = os.path.join(ROOT, "dr4_push_2026_11_05", "DP3_release_day", "release_2026_12_02")
HOME_RE = re.compile(r"/(?:Users|home)/[^/\s\"']+")
ARGS = ["--r-json", "--g14-out", "--branch-out", "--stopped-out", "--vet1-out", "--mwb1-out", "--lfl1-out", "--mwb1-random-out",
        "--lfl1-random-out", "--sb1-json", "--sb1-out", "--sb1-single-out", "--spm1-report", "--smf1-json"]
SCRUBBED = []


def scrub(s):
    t = HOME_RE.sub("<home>", s)
    if t != s:
        SCRUBBED.append(s[:60])
    return t


def under(path, parent):
    p, q = os.path.realpath(path), os.path.realpath(parent)
    return p == q or p.startswith(q + os.sep)


def disp(path, src, a):
    """a path as shown in the ledger: repo-relative inside the repo, else <results>/... or <--arg>/name (no absolute paths)."""
    if under(path, ROOT):
        return os.path.relpath(path, ROOT)
    if under(path, a.results):
        return "<results>/" + os.path.relpath(path, a.results)
    return f"<{src.get('arg') or 'outside the repo'}>/" + os.path.basename(path)


def disp_dir(d):
    return os.path.relpath(d, ROOT) if under(d, ROOT) else "<outside the repo>/" + os.path.basename(os.path.abspath(d))


class Missing(Exception):
    pass


def resolve(src, sid, a):
    """-> absolute path or None (source not given / not expected in this mode)."""
    if a.rel not in src.get("rels", ["dr4", "dr3"]):
        return None
    arg = src.get("arg")
    if arg:
        v = getattr(a, arg[2:].replace("-", "_"))
        if v:
            return os.path.abspath(v)
    root = src.get("root")
    if root == "arg":
        return None
    name = src["pattern"].replace("{rel}", src["rel_token"][a.rel])
    if root == "results":
        return os.path.join(os.path.abspath(a.results), name)
    if root == "repo":
        return os.path.join(ROOT, name)
    raise SystemExit(f"spec: unknown root for source {sid}")


CACHE = {}


def load(path, fmt):
    key = (path, fmt)
    if key not in CACHE:
        if fmt == "json":
            CACHE[key] = json.loads(open(path, encoding="utf-8").read(), parse_float=str, parse_int=str,
                                    parse_constant=str)
        else:
            CACHE[key] = open(path, encoding="utf-8", errors="replace").read().splitlines()
    return CACHE[key]


def jget(obj, path):
    cur = obj
    for step in path:
        if step == "labels_or_flat":
            if isinstance(cur, dict) and "labels" in cur:
                cur = cur["labels"]
            continue
        if isinstance(step, str) and step.startswith("*except:"):
            if not isinstance(cur, dict):
                raise Missing(step)
            cur = {k: v for k, v in cur.items() if k != step[len("*except:"):]}
            continue
        if not isinstance(cur, dict) or step not in cur:
            raise Missing(str(step))
        cur = cur[step]
    return cur


def grp(m, g):
    return m.group(0) if g in (0, "0", None) else m.group(g)


def extract(ext, data, rel):
    ext = ext.get("by_rel", {}).get(rel, ext)
    t = ext["type"]
    if t == "json":
        return jget(data, ext["path"])
    lines = data
    sec_rx = re.compile(ext["section"]) if ext.get("section") else None
    if t == "line":
        rx = re.compile(ext.get("regex_by_rel", {}).get(rel, ext["regex"]))
        hits, sec = [], None
        for l in lines:
            if sec_rx is not None and sec_rx.match(l):
                sec = sec_rx.match(l).group("sec")
                continue
            m = rx.match(l)
            if m:
                hits.append(grp(m, ext.get("group", 0)) if sec_rx is None else {"analysis": sec, "value": grp(m, ext.get("group", 0))})
        if not hits:
            raise Missing(rx.pattern)
        return hits if ext.get("all") else hits[0]
    if t == "block":
        an, stp, rx = re.compile(ext["anchor"]), re.compile(ext["stop"]), re.compile(ext["regex"])
        hits, inside, sec = [], False, None
        for l in lines:
            if sec_rx is not None and sec_rx.match(l):
                sec = sec_rx.match(l).group("sec")
                inside = False
                continue
            if an.match(l):
                inside = True
                continue
            if inside and stp.match(l):
                inside = False
            if inside:
                m = rx.match(l)
                if m:
                    hits.append(grp(m, ext.get("group", 0)) if sec_rx is None else {"analysis": sec, "value": grp(m, ext.get("group", 0))})
        if not hits:
            raise Missing(rx.pattern)
        return hits if ext.get("all") else hits[0]
    if t == "json_in_line":
        rx = re.compile(ext["regex"])
        hits = []
        for l in lines:
            m = rx.match(l)
            if m:
                obj = json.loads(m.group("json"))
                v = jget(obj, ext["path"])
                hits.append(({"analysis": m.group("id")} if "id" in m.groupdict() else {}) | {"value": v})
        if not hits:
            raise Missing(rx.pattern)
        if ext.get("all"):
            return hits
        return hits[0]["value"]
    if t == "segment_in_line":
        rx = re.compile(ext["regex"])
        for l in lines:
            m = rx.match(l)
            if m:
                for seg in m.group("seg").split("; "):
                    k, _, v = seg.partition(": ")
                    if k == ext["key"]:
                        return v
                raise Missing(ext["key"])
        raise Missing(rx.pattern)
    raise SystemExit(f"spec: unknown extract type {t}")


def leaves(v):
    """every string a label field holds (for the vocabulary check)."""
    if isinstance(v, str):
        return [v]
    if isinstance(v, list):
        return [x for i in v for x in leaves(i)]
    if isinstance(v, dict):
        if "value" in v and set(v) <= {"value", "analysis"}:
            return leaves(v["value"])
        return [x for i in v.values() for x in leaves(i)]
    return [str(v)]


def show(v):
    if isinstance(v, str):
        return scrub(v)
    return scrub(json.dumps(v, ensure_ascii=False))


def fill_row(r, spec, a):
    out = dict(rank=r["rank"], id=r["id"], tier=r["tier"], family=r["family"], status_today=r["status_today"], kind=r["kind"],
               fields=[], fixed_sentences=r["fixed_sentences"], by_hand=r["by_hand"])
    for k in ("status_sentence", "needs_lead", "note"):
        if k in r:
            out[k] = r[k]
    if r["kind"] == "status_only":
        out["state"] = "STATUS ONLY"
        return out
    fstates, by_name = [], {}
    for f in r["fields"]:
        src = spec["sources"][f["source"]]
        rec = dict(name=f["name"], footing=f["footing"], role=f["role"], source=f["source"])
        if a.rel not in f.get("rels", ["dr4", "dr3"]):
            rec.update(state="NOT IN THIS MODE", value=None, note=f.get("note", ""))
            out["fields"].append(rec)
            continue
        path = resolve(src, f["source"], a)
        if path is None and a.rel not in src.get("rels", ["dr4", "dr3"]):
            rec.update(state="NOT IN THIS MODE", value=None, note=src.get("dr3_note", ""))
            out["fields"].append(rec)
            continue
        rec["file"] = disp(path, src, a) if path else "(not given: " + (src.get("arg") or "?") + ")"
        if not path or not os.path.isfile(path):
            rec.update(state="WAITING", value=None)
            if not f.get("optional"):
                fstates.append("WAITING")
            out["fields"].append(rec)
            continue
        try:
            data = load(path, src["format"])
            v = extract(f["extract"], data, a.rel)
        except Missing as e:
            if f.get("absent_ok"):
                rec.update(state="NO MATCH (allowed)", value=None)
                out["fields"].append(rec)
                by_name[f["name"]] = None
                continue
            rec.update(state="PARSE FAILED", value=None, missing=scrub(str(e)))
            fstates.append("PARSE FAILED")
            out["fields"].append(rec)
            continue
        except (ValueError, OSError) as e:
            rec.update(state="PARSE FAILED", value=None, missing=f"unreadable: {type(e).__name__}")
            fstates.append("PARSE FAILED")
            out["fields"].append(rec)
            continue
        g = f.get("gate")
        if g is not None:
            other = by_name.get(g["field"])
            rec["gate"] = g
            if other != g["equals"]:
                rec.update(state="GATED", value=g["otherwise"], gated_by=dict(field=g["field"], value=other))
                out["fields"].append(rec)
                by_name[f["name"]] = g["otherwise"]
                continue
        rec.update(state="FILLED", value=v, shown=show(v))
        by_name[f["name"]] = v
        if f["role"] == "label":
            words = spec["vocab"][f["vocab"]]["words"]
            bad = [w for w in leaves(v) if w not in words]
            rec["vocab"] = f["vocab"]
            if bad:
                rec.update(state="VOCAB FAIL", outside_vocab=bad)
                fstates.append("VOCAB FAIL")
        out["fields"].append(rec)
    if "PARSE FAILED" in fstates:
        st = "PARSE FAILED"
    elif "VOCAB FAIL" in fstates:
        st = "VOCAB FAIL"
    elif r["kind"] == "by_hand":
        st = "BY HAND"
    elif "WAITING" in fstates or not any(x["state"] in ("FILLED", "GATED", "NO MATCH (allowed)") for x in out["fields"]):
        st = "WAITING"
    else:
        st = "FILLED"
    out["state"] = st
    return out


def md_value(rec):
    v = rec.get("value")
    if rec["state"] in ("WAITING", "PARSE FAILED", "NOT IN THIS MODE", "NO MATCH (allowed)"):
        extra = f" (missing: `{rec['missing']}`)" if rec.get("missing") else ""
        note = f" {rec['note']}" if rec.get("note") else ""
        return f"*{rec['state']}*{extra}{note}"
    if rec["state"] == "GATED":
        return f"`{rec['value']}` (gate: `{rec['gate']['field']}` reads `{rec['gated_by']['value']}`, not `{rec['gate']['equals']}`; {rec['gate']['cite']})"
    if isinstance(v, list):
        return "<br>".join(f"`{show(x)}`" for x in v) or "`[]`"
    tag = f" **{rec['state']}** {rec.get('outside_vocab')}" if rec["state"] == "VOCAB FAIL" else ""
    return f"`{show(v)}`{tag}"


def write_md(path, tag, rel, rows, counts, spec, a):
    L = [f"# DR4LED1 ledger: {tag}", ""]
    if rel == "dr3":
        L += ["**CODE-PATH REHEARSAL ON DR3 DATA. NON-SCORING (Amendment 7(e)). Evidence for nothing.** Every number below is a",
              "DR3 dry-run or DR3 rehearsal output relayed to test the ledger's reading of the files; none is a result.", ""]
    for s in spec["standing"]:
        L.append(f"- {s['text']} ({s['cite']})")
    L += ["", f"Mode: `{rel}`; results folder: `{scrub(disp_dir(a.results))}` (read-only). "
          "The ledger relays: values and labels are copied from the files named; it computes no statistic and derives no label.",
          "Each footing is on its own line; nothing is pooled. In the tables a `|` inside a value is written `\\|` (markdown); "
          f"LEDGER_{tag}.json holds every value exactly as the source gives it.", "",
          "Row states: " + ", ".join(f"{k} {v}" for k, v in counts.items()), ""]
    for r in rows:
        L.append(f"## {r['rank']}. {r['id']} ({r['tier']}, {r['family']}): {r['state']}")
        L.append(f"Status today: {r['status_today']}")
        if r.get("note"):
            L.append(f"Note: {r['note']}")
        if r.get("status_sentence"):
            L.append(f"Status sentence: {r['status_sentence']['text']} ({r['status_sentence']['cite']})")
        if r["fields"]:
            L += ["", "| footing | field | label/value | state | source |", "|---|---|---|---|---|"]
            for x in r["fields"]:
                cell = md_value(x).replace("|", "\\|")
                L.append(f"| {x['footing']} | {x['name']} | {cell} | {x['state']} | `{x.get('file', '-')}` |")
        if r["fixed_sentences"]:
            L += ["", "Required beside it:"]
            L += [f"- {s['text']} ({s['cite']}{'' if s.get('form') == 'verbatim' else '; condensed, read the cited lines'})" for s in r["fixed_sentences"]]
        if r["by_hand"]:
            L += ["", "By hand (no script produces these):"]
            L += [f"- {b['what']}; needs: {b['needs']} ({b['cite']})" for b in r["by_hand"]]
        if r.get("needs_lead"):
            L += ["", f"**NEEDS LEAD:** {r['needs_lead']['why']}"]
            L += [f"- reading: {x['text']} ({x['cite']})" for x in r["needs_lead"]["readings"]]
        L.append("")
    if SCRUBBED:
        L += [f"Home-directory paths replaced by `<home>` in {len(SCRUBBED)} copied value(s).", ""]
    open(path, "w", encoding="utf-8").write("\n".join(L) + "\n")


def main():
    ap = argparse.ArgumentParser(description="DR4LED1 ledger filler (relays only)")
    ap.add_argument("--spec", default=os.path.join(HERE, "ledger_spec.json"))
    ap.add_argument("--results", required=True)
    ap.add_argument("--rel", required=True, choices=["dr4", "dr3"])
    ap.add_argument("--tag", required=True)
    ap.add_argument("--out-dir", default=HERE)
    for x in ARGS:
        ap.add_argument(x)
    a = ap.parse_args()
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", a.tag):
        print("REFUSED: --tag must be letters, digits, '_', '.', '-'"); return 2
    if under(a.out_dir, a.results) or under(a.out_dir, RELEASE_DIR):
        print("REFUSED: the output folder may not be the results folder or the release folder (read-only)"); return 2
    if not os.path.isdir(a.results):
        print(f"REFUSED: results folder not found: {a.results}"); return 2
    spec = json.load(open(a.spec, encoding="utf-8"))
    rows = [fill_row(r, spec, a) for r in sorted(spec["rows"], key=lambda r: r["rank"])]
    order = ["FILLED", "WAITING", "BY HAND", "STATUS ONLY", "PARSE FAILED", "VOCAB FAIL"]
    counts = {k: sum(1 for r in rows if r["state"] == k) for k in order}
    os.makedirs(a.out_dir, exist_ok=True)
    base = os.path.join(a.out_dir, f"LEDGER_{a.tag}")
    js = dict(lane="DR4LED1", tag=a.tag, rel=a.rel, non_scoring=(a.rel == "dr3"), spec_sha_note="see ledger_spec.json",
              standing=spec["standing"], counts=counts, rows=rows, home_paths_scrubbed=len(SCRUBBED))
    open(base + ".json", "w", encoding="utf-8").write(scrub(json.dumps(js, indent=1, ensure_ascii=False)) + "\n")
    write_md(base + ".md", a.tag, a.rel, rows, counts, spec, a)
    print(f"DR4LED1 ledger {a.tag} ({a.rel}{', NON-SCORING code-path rehearsal' if a.rel == 'dr3' else ''}): {len(rows)} rows")
    for k in order:
        print(f"  {k:<12} {counts[k]}")
    for r in rows:
        if r["state"] in ("PARSE FAILED", "VOCAB FAIL"):
            bad = [f"{x['name']}: {x.get('missing') or x.get('outside_vocab')}" for x in r["fields"] if x["state"] in ("PARSE FAILED", "VOCAB FAIL")]
            print(f"  {r['state']}: {r['id']}: " + "; ".join(scrub(str(b)) for b in bad))
    print(f"wrote {scrub(disp_dir(a.out_dir))}/LEDGER_{a.tag}.md / .json")
    return 1 if counts["PARSE FAILED"] or counts["VOCAB FAIL"] else 0


if __name__ == "__main__":
    sys.exit(main())
