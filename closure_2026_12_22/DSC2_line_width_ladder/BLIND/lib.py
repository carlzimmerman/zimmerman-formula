import os
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np, pandas as pd, io, json
HERE=os.path.dirname(os.path.abspath(__file__)); GIV=os.path.join(HERE,"..","given")
SGA=os.environ.get("SGA_CSV","")
def tsv(fn):
    L=[l for l in open(os.path.join(GIV,fn)) if not l.startswith("#") and l.strip()]
    df=pd.read_csv(io.StringIO(L[0]+"".join(L[3:])),sep="\t",dtype=str)
    for c in df: df[c]=pd.to_numeric(df[c].str.strip(),errors="coerce") if c not in("AWES","AName1","AName2","overview") else df[c].str.strip()
    return df
