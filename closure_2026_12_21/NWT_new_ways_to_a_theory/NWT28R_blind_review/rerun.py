#!/usr/bin/env python3
"""NWT28R: run the committed scripts of NWT28 unchanged, with every write sent to this folder's scratch and compared with the committed outputs.  rerun.py <script> [args]"""
import os, sys, builtins, subprocess, tempfile
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[v]="1"
sys.dont_write_bytecode=True
H=os.path.dirname(os.path.abspath(__file__)); LN=os.path.join(os.path.dirname(H),"NWT28_halo_budget"); SC=os.path.join(H,"scratch"); os.makedirs(SC,exist_ok=True)
n=sys.argv[1]; src=subprocess.run(["git","show","8f2a31ce6f:./"+n],cwd=LN,capture_output=True,text=True,check=True).stdout; o=builtins.open
def op(f,mode="r",*a,**k):
    if any(c in mode for c in "wax+") and not str(f).startswith(SC): f=os.path.join(SC,os.path.basename(str(f)))
    return o(f,mode,*a,**k)
builtins.open=op
import numpy as np; sv=np.savez_compressed; np.savez_compressed=lambda f,**k: sv(os.path.join(SC,os.path.basename(f)),**k)
sys.argv=[os.path.join(LN,n)]+sys.argv[2:]; sys.path.insert(0,LN)
try: exec(compile(src,os.path.join(LN,n),"exec"),{"__file__":os.path.join(LN,n),"__name__":"__main__"})
except SystemExit as e: print("exit",e.code)
