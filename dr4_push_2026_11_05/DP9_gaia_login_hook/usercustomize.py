"""DP9 (2026-12-02, Gaia DR4 release day): sign the frozen fetchers in to the ESA Gaia archive without editing them.

Owner's words in chat, 2026-12-02, after ESA's anonymous queue refused every job from 06:00 EST: "log me in then bro".
It reverses decision 2026-11-15b T3 (anonymous access) for the release-day fetches only.

How it works: with this folder on PYTHONPATH, Python imports this file at start-up (usercustomize). If the environment
variable DR4_GAIA_CREDENTIALS names a readable file, it calls astroquery's Gaia.login(credentials_file=...) once. Every
fetcher of the chain (SPM1, DP5's two fetchers, dry_run_driver, build_catalog's stage G, q1_pilot_ranges for the cones)
uses the same `from astroquery.gaia import Gaia` object, so they all run as the logged-in user. No query text, table,
column, cut or output changes. The credentials file (two lines: user name, password) is written by the owner, kept
outside the repository with mode 600, and never read, printed or logged by the session; this hook passes its path
only. Without the variable this file does nothing.
"""
import os
import sys

_path = os.environ.get("DR4_GAIA_CREDENTIALS", "")
if _path:
    try:
        if not os.path.isfile(_path):
            raise FileNotFoundError("DR4_GAIA_CREDENTIALS does not name a file")
        if os.stat(_path).st_mode & 0o077:
            raise PermissionError("credentials file must be mode 600 (chmod 600)")
        from astroquery.gaia import Gaia
        import logging
        logging.getLogger("astroquery").setLevel(logging.WARNING)
        Gaia.login(credentials_file=_path)
        ok = bool(getattr(Gaia, "_TapPlus__isLoggedIn", False))
        sys.stderr.write("DP9: Gaia archive login %s\n" % ("OK" if ok else "FAILED (continuing anonymous)"))
    except Exception as exc:
        sys.stderr.write("DP9: Gaia archive login FAILED (%s); continuing anonymous\n" % type(exc).__name__)
