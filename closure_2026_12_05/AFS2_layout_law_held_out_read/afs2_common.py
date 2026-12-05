#!/usr/bin/env python3
"""AFS2 shared pieces: imports AFS1's code read-only (bytecode off) from closure_2026_12_05/AFS1_symbolic_search_across_gates/.
A formula that holds out is a description of these data, not a theory and not a replacement of rules 5 and 6; the adopted
rules change only by the owner's dated decision. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing."""
import os, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); AFS1 = os.path.join(os.path.dirname(HERE), "AFS1_symbolic_search_across_gates")
sys.path.insert(0, AFS1)
from afs1_common import *          # noqa: F401,F403  (read-only import)
from afs1_common import HEADER as HEADER1
HERE = os.path.dirname(os.path.abspath(__file__))   # re-set: afs1_common's star import overwrites HERE with AFS1's folder
HEADER = ("A formula that holds out is a description of these data, not a theory and not a replacement of rules 5 and 6; the adopted "
          "rules change only by the owner's dated decision. POST HOC in design (criteria written after AFS1's real read was seen). "
          "G0, G1, G4, G5, G8, G9, G14 are NOT COMPUTABLE FROM A FORMULA. kappa = 1/2 and 5.41 FITTED. Footings never pooled. "
          "Rule 6 and P9 stay ADOPTED. The registered DR4 wide-binary label is UNDECIDED on both footings. Adopts nothing.")
