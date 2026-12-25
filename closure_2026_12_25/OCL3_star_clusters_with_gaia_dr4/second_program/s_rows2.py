"""The last row and word 2 (the first run was stopped with its shell before these)."""
import s_rows as R
src=open(R.__file__).read(); i=src.index("    row('part along"); ns=vars(R); exec('if 1:\n'+src[i:],ns)
