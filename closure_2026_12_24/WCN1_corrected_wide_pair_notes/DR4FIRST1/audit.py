#!/usr/bin/env python3
"""Runs ../wcn1_audit.py on this note; --mutate as there."""
import os, subprocess, sys
sys.exit(subprocess.run([sys.executable, "-B", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "wcn1_audit.py"), "DR4FIRST1"] + sys.argv[1:]).returncode)
