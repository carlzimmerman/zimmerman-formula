"""WLS1: LSP1's shear sums (lsp1_sums.py, unchanged but for the list and the folder) round every lens of wls1_list.py and 24 random points near each. python3 -W ignore -B wls1_sums.py field kids|dec_ <part> <parts>. Prints no signal"""
import os, sys; H1 = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "LSP1_light_against_spin"); sys.path.insert(0, H1); s = open(os.path.join(H1, "lsp1_sums.py")).read(); W = os.path.join(H1, "..", "..", "_external_data", "wls1")
for a, b in (('S + "/field.pkl"', 'WLS + "/all.pkl"'), ('os.path.join(S, f"{what}_', 'os.path.join(WLS, f"{what}_')): assert s.count(a) == 1; s = s.replace(a, b)
exec(compile(s, "lsp1_sums", "exec"), {"__name__": "__main__", "WLS": W})
