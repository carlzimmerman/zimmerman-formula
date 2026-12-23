import json,os
H=os.path.dirname(os.path.abspath(__file__))+"/parts/"
for f in("T4","T4x","T4y"):
    for l in open(H+f+".jsonl"):
        o=json.loads(l);print(f,o["ft"],o["a3"],o["a4"],"n",o["n"],"h",o["h"],"recoil",o["recoil"],"seed",o["seed"],"| pull",o["mean"],"swing",max(o["swing"]),"R1",o["R1"],o["R1_068"],"| joined %.1f of %.0f"%(o["joined"],o["total"]),"inside r8 joined %.1f loose %.1f share %.2f"%(*o["within_r8_charge"],o["loose_share_r8"]),"loose by radius",o["loose_by_radius"],"| erg: net lost %.2e surplus %.2e supplied %.2e friction %.2e push %.2e"%tuple(o[k] for k in("net_lost_erg","join_surplus_erg","join_supplied_erg","lost_friction_erg","join_push_erg")),"miss %.1e cap %.0e"%(o["miss"],o["cap"]))
