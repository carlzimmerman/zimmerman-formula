"""One line per run and sample, a0 free, from the r1_*.out files."""
import re,glob,sys
for f in ("B","B_n2","B_ownT","B_ring","B_plus","B_q7","B_plus_q7","A","A_n2","A_plus","AB","AB_n2","AB_ownT","AB_plus","AB_plus_q7","X","X_n2","B_lin","B_lin_n2","B_lin_plus_q7","A_lin","AB_lin_plus_q7","X_lin"):
    z=None
    for l in open(f"r1_{f}.out"):
        m=re.match(r"== (\S+): (\d+)",l)
        if m: z=m[1]; print(f"\n{f:10s} {z:9s} {m[2]:>3s}",end="")
        if "size on round" in l and "a0 free" in l: print("  A",l.split("A=")[1].strip().replace("  own sizes "," | "),end="")
        m=re.match(r"  (settle|hollow|ball) +a0 free +over round +(\S+) =(\S+) err, w/o 3 best +([^,]+),.*over action +(\S+) =(\S+) err.*leftover (\S+) own (\S+)",l)
        if m: print(f" || {m[1]} {m[2]} ({m[3]}e; {m[4]}) act {m[5]} ({m[6]}e) left {m[7]}|{m[8]}" if m[1]=="settle" else f" || {m[1]} {m[2]} ({m[3]}e)",end="")
print()
