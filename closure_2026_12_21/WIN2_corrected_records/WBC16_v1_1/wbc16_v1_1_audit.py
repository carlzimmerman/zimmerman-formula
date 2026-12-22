#!/usr/bin/env python3
"""Audit of WBC16 version 1.1: the shared code is ../win2_star_audit.py. Writes wbc16_v1_1_audit.out; with --mutate wbc16_v1_1_audit_MUTATE.out."""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from win2_star_audit import run
run("WBC16")
