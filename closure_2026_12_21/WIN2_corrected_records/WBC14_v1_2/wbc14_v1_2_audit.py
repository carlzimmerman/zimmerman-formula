#!/usr/bin/env python3
"""Audit of WBC14 version 1.2: the shared code is ../win2_star_audit.py. Writes wbc14_v1_2_audit.out; with --mutate wbc14_v1_2_audit_MUTATE.out."""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from win2_star_audit import run
run("WBC14")
