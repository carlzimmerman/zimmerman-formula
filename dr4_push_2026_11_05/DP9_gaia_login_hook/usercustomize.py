"""DP9 (2026-12-02, Gaia DR4 release day): sign the frozen fetchers in to the ESA Gaia archive without editing them.

Owner's words in chat, 2026-12-02, after ESA's anonymous queue refused every job from 06:00 EST: "log me in then bro".
It reverses decision 2026-11-15b T3 (anonymous access) for the release-day fetches only.

How it works: with this folder on PYTHONPATH, Python imports this file at start-up (usercustomize). If the environment
variable DR4_GAIA_CREDENTIALS names a readable file, an import hook waits for `astroquery.gaia` to be imported and then
calls Gaia.login(credentials_file=...) once. So only a process that actually imports the archive client logs in; the
offline steps (pipeline fits, scorers) never touch ESA. Every fetcher of the chain uses the same
`from astroquery.gaia import Gaia` object, so they all run as the logged-in user. No query text, table, column, cut or
output changes.

v2 (2026-12-02, after a second session found v1's stderr line inside captured outputs such as G3_queries.adql): the
status line ("login OK" / "login FAILED (...)", with the process's script name and UTC time) goes to the file named by
DR4_GAIA_LOGIN_LOG (default: next to the credentials file, `dp9_login.log`), never to stdout or stderr.

The credentials file (two lines: user name, password) is written by the owner, kept outside the repository with mode
600, and never read, printed or logged by the session; this hook passes its path only. Without the variable this file
does nothing. Any failure falls back to anonymous access.
"""
import os
import sys

_path = os.environ.get("DR4_GAIA_CREDENTIALS", "")


def _log(msg):
    try:
        import time
        lp = os.environ.get("DR4_GAIA_LOGIN_LOG") or os.path.join(os.path.dirname(_path) or ".", "dp9_login.log")
        with open(lp, "a") as f:
            f.write("%s pid %d %s: %s\n" % (time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), os.getpid(),
                                           os.path.basename(sys.argv[0]) if sys.argv and sys.argv[0] else "-", msg))
    except Exception:
        pass


def _login(gaia_module):
    try:
        if not os.path.isfile(_path):
            raise FileNotFoundError("DR4_GAIA_CREDENTIALS does not name a file")
        if os.stat(_path).st_mode & 0o077:
            raise PermissionError("credentials file must be mode 600")
        import logging
        logging.getLogger("astroquery").setLevel(logging.ERROR)
        import io, contextlib
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(buf):
            gaia_module.Gaia.login(credentials_file=_path)
        ok = bool(getattr(gaia_module.Gaia, "_TapPlus__isLoggedIn", False))
        _log("Gaia archive login OK" if ok else "Gaia archive login FAILED (not logged in); continuing anonymous")
    except Exception as exc:
        _log("Gaia archive login FAILED (%s); continuing anonymous" % type(exc).__name__)


if _path:
    import importlib.abc

    class _GaiaLoginFinder(importlib.abc.MetaPathFinder):
        def find_spec(self, fullname, path, target=None):
            if fullname != "astroquery.gaia":
                return None
            sys.meta_path.remove(self)                 # one shot; find the real spec with the other finders
            import importlib.util
            spec = importlib.util.find_spec(fullname)
            if spec is None or spec.loader is None:
                return spec
            real_exec = spec.loader.exec_module

            def exec_module(module):
                real_exec(module)
                _login(module)
            spec.loader.exec_module = exec_module
            return spec

    sys.meta_path.insert(0, _GaiaLoginFinder())
