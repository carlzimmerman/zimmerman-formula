# DPS1 fetch log (no home paths; `<scratch>` is a session scratch directory outside the repository)

**Carl's GO, verbatim:** "go" (typed twice), 2026-12-09 about 01:49 UTC, in the coordinating chat, answering the ask
"GO to fetch Donlon's 53-pulsar catalogue for G16". Scope: the arXiv abstract / HTML / PDF of arXiv:2501.03409 and
the catalogue files it points to. Nothing else was fetched (no other paper, no ATNF, no Gaia). Anonymous, no account,
no terms accepted on Carl's behalf. Command-line `curl` only; no browser tab.

| UTC | URL | result | file | bytes | sha256 |
|---|---|---|---|---|---|
| 2026-12-09T01:53:41Z | https://arxiv.org/abs/2501.03409 | 200 | `<scratch>/dps1_untrusted_paper_20261209T015341/abs.html` | 44395 | cd1af011994b6002c801b86353a8d9904a734eb20b1dbecdd7482a290e4af71e |
| 2026-12-09T01:53:41Z | https://arxiv.org/pdf/2501.03409 (v2, 22 May 2025, 13 pages) | 200 | `<scratch>/dps1_untrusted_paper_20261209T015341/paper.pdf` | 857241 | 074fac4312262ee6d9d03d6cbdb132e5a92ff58df158fd27e12d017461f8356f |
| 2026-12-09T01:54:28Z | https://github.com/thomasdonlon/Empirical_Model_MSP_Spindown_Accels/archive/refs/heads/main.zip (and .../master.zip) | timed out, no bytes | - | - | - |
| 2026-12-09T01:55:30Z | HEAD of https://github.com/thomasdonlon/Empirical_Model_MSP_Spindown_Accels and of the codeload URL below | 200 (headers only) | - | - | - |
| 2026-12-09T01:55:33Z | https://codeload.github.com/thomasdonlon/Empirical_Model_MSP_Spindown_Accels/zip/refs/heads/main | 200 | `<scratch>/dps1_untrusted_repo_20261209T015428/repo_main.zip` | 29252 | 306347f665f16b858c006284e4835f8e2957d5e90536ef4476e272df8dd751e7 |

The repository URL is the one the paper prints (PDF text, section II: "publicly available at https://github.com/
thomasdonlon/Empirical_Model_MSP_Spindown_Accels"). Archive commit id (zip comment): 6cb4e31f6b2e732f5973b024634507c2e4f59988.
Files inside (dated 2025-12-03), sha256:

| file | sha256 |
|---|---|
| README.md | 3c4d99fc31add0ba908a053558005387f073f356ba433fe0b0c63f5a71b28821 |
| v1/binary_only.csv | 423c00c0d312bbb84255f451e949b3b6ad0c2ab8239b864ee173a2757424ffc8 |
| v1/data.csv | cdb4d34fcd8800a9b3ca1b1367f33acf35b65bb1550720cee989d5a9594d2ea0 |
| v2/binary_only.csv | dec7403b5a62abcfec22e5dcce8bd4b36c65437920534992365285a5f751470f |
| v2/data.csv | 2b2f20c3ced2f9336dbcc7eef4e813a9751721d7698a39c58f383cb950db86d5 |
| v3/binary_only.csv | 626df25bb4b4db5eeb51f49f73c158026b361cc2a7573c955e81051846e600d0 |
| **v3/data.csv (graded; README: "final version that was used in the published version")** | 35a03b5db490fc90ec0360d06b6bc8046e4df4eb8b436dabc0001a1a5ca59e02 |

Sealed file written by `dps1_seal.py` from v3/data.csv: `<scratch>/dps1_sealed/dps1_sealed_measured.csv`,
sha256 1a88093ee746a58ff905b1b866f2c671b38bfb408e92783a4952bc65acec2a5d. The fetched files are not committed.

## The two unverified facts

- "27 to 53 pulsars": **held.** The abstract states the method doubles the count "from 27 to 53 sources".
- "catalogue public on GitHub": **held.** At the URL the paper prints; three versions (v1 arXiv, v2 updated
  distances, v3 published), README with column definitions.
- "empirical magnetic-braking spin-down calibration": **held** (sections III and IV A; see the circularity note).
