"""Check 200-kpc and 2-Mpc comoving radii and KD1's canonical early-universe coefficient."""
import json
from pathlib import Path
import sys
from unittest.mock import patch

import evolve as ev


if __name__=="__main__":
    result=[]
    bbn=ev.KD["footings"]["canonical"]["mu_star"]
    for radius,mus in ((200.,(3.71,198.25,bbn)),(2000.,(bbn,))):
        with patch.object(ev,"R",radius):
            for mu in mus:
                row=ev.Flow(mu,192).run(.2,512)
                row.update(comoving_radius_kpc=radius,mu_source="KD1 mu_star" if mu==bbn else "COL1 bracket")
                result.append(row)
    Path(sys.argv[1]).write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
