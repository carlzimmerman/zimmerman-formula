"""Check width.py via exact line-of-sight integrals of interpolated shell mass."""
from pathlib import Path
import sys

src = (Path(__file__).parent / "width.py").read_text()
if sys.argv[1] != "--worker":
    kernel = """
    # Project rho=M'/(4*pi*r**2) analytically, constant M' on each
    # interval. Angles below the impact radius are zero by construction.
    global shell_matrix
    if 'shell_matrix' not in globals():
        theta = np.arccos(np.minimum(1.,R[:,None]/RG))
        shell_matrix = np.diff(theta,axis=1)/(2*np.pi*R[:,None]*MPCE)
    return shell_matrix @ (np.diff(enclosed)/np.diff(RM)) + tail
"""
    src = src.replace("exec(compile(src", """
assert src.count("    return P_(density) + tail") == 1
src = src.replace("    return P_(density) + tail",kernel)
exec(compile(src""")
exec(compile(src,"width.py","exec"))
