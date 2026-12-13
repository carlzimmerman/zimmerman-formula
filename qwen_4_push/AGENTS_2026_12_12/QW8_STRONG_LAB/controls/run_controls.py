"""QW8_STRONG_LAB -- control harness entry point (C1-C7).

The implementation lives in ../scripts/qw8_controls.py.  C3 and C4 are NOT EVALUATED:
no reliable QNM eigenvalue solver was built; reporting them as passes would be a
fabrication.
"""
import os
import runpy
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
runpy.run_path(os.path.join(HERE, "..", "scripts", "qw8_controls.py"), run_name="__main__")
