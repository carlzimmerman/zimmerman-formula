"""Use a non-nested mass grid and a time-only refinement to check aperture binning."""
import json
from pathlib import Path
import sys

from live import simulate


if __name__=="__main__":
    cases=[simulate(n,steps,"native",3.) for n,steps in ((701,9000),(701,18000),(1501,18000))]
    for case in cases:
        assert case["status"]=="z0" and case["first_exterior_gas_inversion"] is None
        assert case["first_exterior_cold_inversion"] is None
    Path(sys.argv[1]).write_text(json.dumps(cases,indent=2,allow_nan=False)+"\n")
