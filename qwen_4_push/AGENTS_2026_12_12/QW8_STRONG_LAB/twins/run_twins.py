"""QW8_STRONG_LAB -- twin harness entry point (T1-T6).

The implementation lives in ../scripts/qw8_twins.py; this wrapper exists so the
twin/control harnesses sit where the wave brief expects them.  Each twin is a frozen
mutation of a tier input; a twin that passes is a criteria error and is reported in
DEPARTURES.md (T2 is caught at OPEN, not FAIL).
"""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
runpy.run_path(os.path.join(HERE, "..", "scripts", "qw8_twins.py"), run_name="__main__")
