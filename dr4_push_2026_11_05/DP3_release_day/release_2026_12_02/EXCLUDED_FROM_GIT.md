# Release-folder files kept out of git and the public archive (2026-12-02)

Reason per group: large rebuildable arrays; ESA documentation pages and schema listing (ESA's content; URL, UTC and sha256 recorded instead); files that hold this machine's home path (tracebacks, the absolute-path manifest). sha256 of each:

    2bc0ea726dd7da275c4eecc3091913e7496abf46cf4f72815e7babf64c916e4e  stage_A_nss0.npz
    18b1809d9874f960aae50bbaaab368441bbd9f87fe1aa7c66a6a359b02000e3d  VRUWE_ruwe_join.npz
    938fcbd9eed2eb9ea3ff332524fc02e35a06b751678b831519c41ea53cdc51fc  stage_G_corr_primary_before_G11S_prefetch.npz
    a2abe7ccec94d34dc31779736653c37e691451d4650318eae6691e70e40a21fa  datamodel/fetched_utc.txt
    a6b8e595939330af1c3f0dc267c02b5e5ca60eae6c37671d9c0d7453caa7c5c0  datamodel/gdr4_chap_datamodel.html
    21e84d36ae63c261f19a89270063659fcc7fd36207eee44718c6358f049b26c5  datamodel/gdr4_doc_index.html
    c9337493c371a7555e9ba54ab3d92c207c8898f1ab10236b24a987030ca6651c  datamodel/gdr4_nss_acceleration_astro.html
    d07f84fe503ba89f3bb07fcecd9aa916a6edc197364fa8d2ffaf584bda4b58dc  datamodel/gdr4_nss_epoch_flags.html
    cc75071a42067b080822d5cc2ec799fa98064dfa4cb32eef6cc16d78e0f9247a  datamodel/gdr4_nss_index.html
    6f8421f4ff4ccc9bfb8e5e79660319fab3ff0295916675d30052ce36d7828872  datamodel/gdr4_nss_multiple_orbits.html
    30536ac728ce422b69bbdd67ece8566c6bc7f34de1dbd8f56dfca0976ed207bf  datamodel/gdr4_nss_non_linear_spectro.html
    9eef5ec1c44573de0ba8ef188b79f0bfcaa943725e80fb93174a354bf764f5b9  datamodel/gdr4_nss_resolved_pair.html
    bd9146cb3991397350f873cf48d9f2bc66a6d7ef6270f2d0ae98afc5ae75704c  datamodel/gdr4_nss_two_body_orbit.html
    45820224d470af8b35cfe3ef523b635647b605ba6277eee068ead0b8ae25a278  datamodel/gdr4_nss_vim_fl.html
    ba42828bd5d4b1239b19c995cab952547b7d6d1f66a3649ae8a7b7f0cfb30488  datamodel/gdr4_optical_pair.html
    60bd5b404ee0fc711afbb7cf9f6e4a9e3b8146a673ef871f9930c8892b8ab187  datamodel/vosi_tables.xml
    7300da69367f12f6ca7fce9c5665f07beedfa008b5dff81b32ab50810ace16e8  neighbours_manifest_dr4_abs.json
    11ad2cc63bf7c357240de4df0a1aaf38335e48ea48e7bd841ef50dca6364ecd6  G11S_prefill_run1_RELPATH.out
    e5e732c02d7e29fce49935748dba43d38537f5f2a84d1340edf42b6f28ed18cf  G11S_prefill_run2_ASYNC_TIMEOUT.out
    a9dee0f72b689e5cfd730ac98db849b6f0e1b0aad880a7d2ab78fe49899754a6  G4_build_catalog.out
    615fe59937eb60eba66fdec948b94c21572922abe20ad48e6a816871a80e6793  G5_fetch_nss_run1_FITS_OBJECT_DTYPE.out
    c11d8337a3c4179e0af9a59035819fa2e3267ee15265ca5837eb546051da4300  G5_fetch_nss_run2_TIMEOUT_after_3_tables.out

G11S_seed_mean/work/ (the 51 rebuilt rung and base catalogues per k; rebuildable with dp8_seed_mean_release.py): 103 files, not committed.

Data model source URLs (read at G1): https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/ and https://gea.esac.esa.int/tap-server/tap/tables

## Archive cone fetch (G7), finished 2026-12-03

`G7_q1_fetch.out` (sha256 2d8b0ac089f0d0ebaaddffa44eeaca73b4164c0250fdd07173beb4b5020aef41): the fetch log, kept out of git because its retry tracebacks hold this machine's home path. Its final lines: 5,734,681 exact cone rows, 9,589 queries (796 truncated results discarded), 2,142 local-extract sources missing (DP10's ESA-added list). `manifest_q1_dr4_all.json` is committed with the full comparison (DR4BLK1 `w3_RESULT_FULL.md`: TRANSPORT IDENTICAL, origin 57603154dd).
