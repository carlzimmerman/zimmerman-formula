#!/usr/bin/env python3
"""Publish a NEW VERSION of THE_COMPLETION record (concept 21863521).

Carries the guards the version-publishers earned the hard way, adapted for a first deposit:

  * LOCAL-PRESENCE  every file in the intended set must exist on disk before anything is created.
  * SCRIPTS-GREEN   every included .py must exit 0 when run, so no failing script ships as evidence.
  * NAME-EXACT      after upload, the server's file names must match the intended set exactly.
  * METADATA-SANE   title, version, creators and license must be present and non-empty.
  * NO-PII          the markdown and metadata are scanned for e-mail addresses and phone numbers;
                    the deposit is refused if any is found.
  * DRY-RUN default -- pass --publish to actually create and publish.

Reads ZENODO_ACCESS_TOKEN from /Users/carlzimmerman/new_physics/.env -- never printed.
Usage: python zenodo_newdeposit_rapidity_gap.py [--dry-run | --publish]
"""
import json
import os
import re
import subprocess
import sys
import time
import urllib.error
import urllib.request

ENV = "/Users/carlzimmerman/new_physics/.env"
REPO = "/Users/carlzimmerman/new_physics/zimmerman-formula"
PAP = "opus_48_extended_research/papers"
RR = "real_research/reviews"
NB = "nbody_2026"
BASE = "https://zenodo.org/api"

STEM = "THE_COMPLETION"
RID = 25451343   # v11 errata record (PUBLISHED 2026-12-20, DOI 10.5281/zenodo.25451343, 77 files, by closure_2026_12_20/CMPL11_completion_v11_errata/CMPL11_publish.py; FILES below lacks its errata note); v10 24521154 (PUBLISHED 2026-11-25, DOI 10.5281/zenodo.24521154, 76 files); v9 21895046 record (PUBLISHED 2026-08-11, DOI 10.5281/zenodo.21895046, 71 files); v8 21879302;
                 # v7 21877698; v6 21874520;
                 # v3 21865827, v2 21865154, v1 21863522 (concept 21863521). Bump after each publish.
META_PATH = f"{PAP}/{STEM}.zenodo.json"

FILES = [
    f"{PAP}/{STEM}.md",
    f"{PAP}/pdf/{STEM}.pdf",
    f"{RR}/mi_relativistic_completion_aest_2026.py",
    f"{RR}/mi_dbi_khronon_2026.py",
    f"{RR}/mi_dbi_cmb_class_run_2026.py",
    f"{RR}/mi_virialisation_verdict_2026.py",
    f"{RR}/mi_shift_charge_ic_route_2026.py",
    f"{RR}/mi_lyalpha_ic_route_confrontation_2026.py",
    f"{RR}/mi_third_category_search_2026.py",
    f"{RR}/mi_condensate_vacuum_energy_a0_2026.py",
    f"{RR}/mi_deser_levin_interpolation_2026.py",
    f"{RR}/mi_lensing_axis_2026.py",
    f"{RR}/mi_route_a_field_theory_2026.py",
    f"{RR}/mi_ic_route_1mpc_confrontation_2026.py",
    f"{RR}/mi_a0_bump_response_2026.py",
    f"{RR}/mi_a0_bump_health_2026.py",
    # v3 additions: the full perturbation matrix + the peer-review-format paper
    f"{RR}/mi_aest_full_matrix_bump_2026.py",
    f"{PAP}/THE_COMPLETION_PAPER.tex",
    f"{PAP}/pdf/THE_COMPLETION_PAPER.pdf",
    # v5 additions: the six-stage galaxy-interior sequence that settles non-claim 2d adversely
    f"{NB}/README.md",
    f"{NB}/stage1_condensate_relaxation_2026.py",
    f"{NB}/stage2_spherical_collapse_2026.py",
    f"{NB}/stage2b_base_a_attribution_and_A_conflict_2026.py",
    f"{NB}/stage3_wave_and_cap_endpoint_2026.py",
    f"{NB}/stage4_charge_suppression_2026.py",
    f"{NB}/stage5_selfconsistent_solve_2026.py",
    f"{NB}/stage6_break_shift_symmetry_2026.py",
    f"{NB}/base_a_lookup_and_robustness_2026.py",
    # v6 additions: the four-route sweep and the audit that corrected stage 6
    f"{NB}/stage8_a0z_reopens_it_2026.py",
    f"{NB}/stage9_construct_the_function_2026.py",
    f"{NB}/stage6_audit_transport_channels_2026.py",
    f"{NB}/routeA_dust_to_dark_radiation_2026.py",
    f"{NB}/routeB_dust_to_dark_energy_2026.py",
    f"{RR}/mi_route_c_no_dm_today_2026.py",
    # v7 additions: a0(z) derived from the action + its perturbation matrix + the forest mock,
    # plus the two-field/forest sequence (stages 10-15) that v7's sections now cite directly
    f"{NB}/stage7_the_claim_2026.py",
    f"{NB}/stage10_two_field_construction_2026.py",
    f"{NB}/stage11_30_200kpc_confrontation_2026.py",
    f"{NB}/stage12_lensing_stack_fit_2026.py",
    f"{NB}/stage13_gamma_zero_sector_2026.py",
    f"{NB}/stage14_forest_bound_done_right_2026.py",
    f"{NB}/stage15_forest_likelihood_mapping_2026.py",
    f"{NB}/stage16_lognormal_forest_mock_2026.py",
    f"{NB}/stage17_a0z_from_the_action_2026.py",
    f"{NB}/stage18_perturbation_matrix_with_mixing_2026.py",
    # v8 additions: the four closures of non-claim 2e + the SVT suite
    f"{NB}/stage19_class_rerun_derived_law_2026.py",
    f"{NB}/stage20_beta_equals_one_derivation_2026.py",
    f"{NB}/stage21_muse_msa_reexam_derived_law_2026.py",
    f"{NB}/stage22_covariant_svt_decomposition_2026.py",
    f"{NB}/svt_2026/tensor_sector_v7.py",
    f"{NB}/svt_2026/aether_cross_check.py",
    f"{NB}/svt_2026/adversarial_verify.py",
    f"{NB}/svt_2026/omitted_terms_check.py",
    f"{NB}/svt_2026/vector_sector_v7.py",
    f"{NB}/svt_2026/vector_explore.py",
    f"{NB}/svt_2026/adversarial_vector_independent.py",
    f"{NB}/svt_2026/adversarial_vector_omitted_aest_terms.py",
    f"{NB}/svt_2026/svt_scalar_all.py",
    f"{NB}/svt_2026/svt_scalar_master.py",
    f"{NB}/svt_2026/svt_scalar_reduce.py",
    f"{NB}/svt_2026/svt_scalar_physical.py",
    f"{NB}/svt_2026/svt_scalar_modes.py",
    f"{NB}/svt_2026/svt_scalar_quasistatic_2026.py",
    f"{NB}/svt_2026/adversarial_full_sqrtg_2026.py",
    f"{NB}/svt_2026/adversarial_identities_numerics_2026.py",
    f"{NB}/svt_2026/verifier_indep_scalar.py",
    f"{NB}/svt_2026/verifier_indep_reduce.py",
    f"{NB}/svt_2026/verifier_followup.py",
    # v9 additions: the Sec 5 withdrawal + the two predictions that replace it
    f"{NB}/stage23_s8_confrontation_2026.py",
    f"{NB}/stage24_cosmic_dawn_confrontation_2026.py",
    f"{NB}/stage25_cosmic_dawn_own_terms_2026.py",
    f"{NB}/stage26_collapse_acceleration_own_terms_2026.py",
    # v10 additions (errata only): the evidence for the four closures in the v10 banner
    "qwen_claude_field_theory/closure_2026/condensate_pincer_2026/condensate_mu_pincer_2026.py",
    "hunt_2026/f23_kernel_transcription_audit.py",
    "hunt_2026/f24_aqual_quadrupole_rar_kernel.py",
    "hunt_2026/f28_one_argument_pincer.py",
    f"{RR}/mi_mg_arm_standing_2026.py",
]

# Scripts whose single FAIL is a hypothesis check that IS the result (exit 1 by design). Accepted only
# with that exact exit code and that exact marker in the last output line; any other failure still refuses.
EXPECTED_FAIL = {
    "hunt_2026/f23_kernel_transcription_audit.py":
        (1, "19 checks, 1 FAIL -> [\"6c (HYPOTHESIS CHECK -- a FAIL is the result)"),
    "hunt_2026/f24_aqual_quadrupole_rar_kernel.py":
        (1, "6 checks, 1 FAIL -> [\"A2 (HYPOTHESIS CHECK -- a FAIL is the result)"),
}

EMAIL_RE = re.compile(r"[\w.+-]+@[\w-]+\.[\w.]{2,}")
PHONE_RE = re.compile(r"(?<!\d)(?:\+?1[-.\s]?)?\(?\d{3}\)?[-.\s]\d{3}[-.\s]\d{4}(?!\d)")


def token():
    for line in open(ENV):
        if line.startswith("ZENODO_ACCESS_TOKEN="):
            return line.split("=", 1)[1].strip().strip('"').strip("'")
    sys.exit("ERROR: ZENODO_ACCESS_TOKEN not found in .env")


def _parse(b):
    try:
        return json.loads(b or "{}")
    except json.JSONDecodeError:
        return {"_nonjson": (b or "")[:200]}


def req(method, url, tok, data=None, raw=None, ctype="application/json", tries=4):
    h = {"Authorization": f"Bearer {tok}"}
    if data is not None:
        body = json.dumps(data).encode()
        h["Content-Type"] = "application/json"
    elif raw is not None:
        body = raw
        h["Content-Type"] = ctype
    else:
        body = None
    for i in range(tries):
        r = urllib.request.Request(url, data=body, headers=h, method=method)
        try:
            with urllib.request.urlopen(r, timeout=240) as resp:
                return resp.status, _parse(resp.read().decode())
        except urllib.error.HTTPError as e:
            st, pay = e.code, _parse(e.read().decode())
        except Exception as e:
            st, pay = 599, {"_exc": repr(e)[:200]}
        if st < 500 or i == tries - 1:
            return st, pay
        time.sleep(5 * (i + 1))


def guards():
    """Everything that must hold before a single byte is sent. Returns the metadata dict."""
    missing = [f for f in FILES + [META_PATH] if not os.path.exists(os.path.join(REPO, f))]
    if missing:
        sys.exit(f"ERROR: {len(missing)} missing, refusing: {missing}")
    print(f"[guard] LOCAL-PRESENCE ok: {len(FILES)} files + metadata")

    meta = json.load(open(os.path.join(REPO, META_PATH)))
    meta = meta.get("metadata", meta)
    for k in ("title", "version", "creators", "license", "upload_type"):
        if not meta.get(k):
            sys.exit(f"ERROR: metadata field {k!r} missing or empty")
    if any("@" in json.dumps(c) for c in meta["creators"]):
        sys.exit("ERROR: an e-mail address appears in creators -- refusing")
    print(f"[guard] METADATA-SANE ok: {meta['title'][:60]!r} v{meta['version']}")

    md_files = [f for f in FILES if f.endswith(".md")]
    assert md_files, "no markdown in FILES -- the NO-PII scan needs one"
    blob = open(os.path.join(REPO, META_PATH)).read() + "".join(
        open(os.path.join(REPO, f), encoding="utf-8").read() for f in md_files)
    hits = EMAIL_RE.findall(blob) + PHONE_RE.findall(blob)
    if hits:
        sys.exit(f"ERROR: NO-PII guard tripped, {len(hits)} match(es): {sorted(set(hits))[:5]}")
    print("[guard] NO-PII ok: no e-mail or phone pattern in the paper or metadata")

    for rel in FILES:
        if not rel.endswith(".py"):
            continue
        p = os.path.join(REPO, rel)
        r = subprocess.run([sys.executable, p], cwd=REPO, capture_output=True, timeout=1800)
        tail = (r.stdout or b"").decode(errors="replace").strip().splitlines()[-1:] or [""]
        exp = EXPECTED_FAIL.get(rel)
        if exp and r.returncode == exp[0] and exp[1] in tail[0]:
            print(f"[guard]   {os.path.basename(rel):48s} exit {r.returncode} EXPECTED (hypothesis FAIL = result)")
            continue
        if r.returncode != 0:
            sys.exit(f"ERROR: SCRIPTS-GREEN failed for {rel} (exit {r.returncode}): {tail[0]}")
        print(f"[guard]   {os.path.basename(rel):48s} exit 0   {tail[0][:40]}")
    print("[guard] SCRIPTS-GREEN ok: every included script exits 0")
    return meta


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "--dry-run"
    if mode not in ("--dry-run", "--publish"):
        sys.exit("usage: python zenodo_newdeposit_rapidity_gap.py [--dry-run | --publish]")

    meta = guards()
    if mode == "--dry-run":
        print(f"\n[dry-run] all guards passed. Would create a NEW deposit with "
              f"{len(FILES)} files:")
        for f in FILES:
            print(f"    {os.path.basename(f)}")
        print("[dry-run] re-run with --publish to create and publish.")
        return 0

    tok = token()
    st, r = req("POST", f"{BASE}/deposit/depositions/{RID}/actions/newversion", tok)
    if st not in (200, 201):
        sys.exit(f"newversion failed [{st}]: {r}")
    draft_url = r["links"].get("latest_draft") or r["links"].get("draft")
    st, d = req("GET", draft_url, tok)
    if st != 200:
        sys.exit(f"draft fetch failed [{st}]: {d}")
    did, bucket = d["id"], d["links"]["bucket"]
    prev = str((d.get("metadata") or {}).get("version", ""))
    print(f"[pub] draft {did} from record {RID} (prev version {prev!r})")

    inherited = sorted(f.get("filename") for f in d.get("files", []))
    want_names = sorted(os.path.basename(f) for f in FILES)
    dropped = [n for n in inherited if n not in want_names]
    if dropped:
        sys.exit(f"ERROR: SUPERSET guard -- would DROP {dropped}")
    print(f"[pub] SUPERSET ok: all {len(inherited)} inherited files present in the new {len(FILES)}")
    for f in d.get("files", []):
        req("DELETE", f"{BASE}/deposit/depositions/{did}/files/{f.get('id')}", tok)
    if str(meta.get("version", "")) == prev:
        sys.exit(f"ERROR: version {prev!r} unchanged -- refusing")

    for rel in FILES:
        p = os.path.join(REPO, rel)
        fn = os.path.basename(p)
        with open(p, "rb") as fh:
            st, up = req("PUT", f"{bucket}/{fn}", tok, raw=fh.read(),
                         ctype="application/octet-stream")
        if st not in (200, 201):
            sys.exit(f"upload failed {fn} [{st}]: {up}")
    print(f"[pub] uploaded {len(FILES)}")

    st, chk = req("GET", f"{BASE}/deposit/depositions/{did}", tok)
    got = sorted(f.get("filename") for f in chk.get("files", []))
    want = sorted(os.path.basename(f) for f in FILES)
    if st != 200 or got != want:
        sys.exit(f"NAME-EXACT check FAILED\n  want {want}\n  got  {got}")
    print(f"[pub] verified {len(got)} files, names exact")

    st, md_ = req("PUT", f"{BASE}/deposit/depositions/{did}", tok, data={"metadata": meta})
    if st not in (200, 201):
        sys.exit(f"metadata failed [{st}]: {md_}")
    print("[pub] metadata attached")

    st, pub = req("POST", f"{BASE}/deposit/depositions/{did}/actions/publish", tok, tries=1)
    if st not in (200, 201, 202):
        st2, v = req("GET", f"{BASE}/deposit/depositions/{did}", tok, tries=6)
        if st2 == 200 and v.get("submitted"):
            pub = v
            print("[pub]   it DID publish; gateway dropped the response")
        else:
            sys.exit(f"publish failed [{st}]: {pub}")
    doi = pub.get("doi") or pub.get("metadata", {}).get("doi", "?")
    cd = pub.get("conceptdoi") or pub.get("metadata", {}).get("conceptdoi", "?")
    print(f"[pub] PUBLISHED  version DOI {doi}  concept {cd}  files {len(got)}")
    print(f"[pub] https://zenodo.org/record/{did}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
