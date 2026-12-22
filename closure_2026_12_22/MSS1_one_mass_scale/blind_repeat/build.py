"""MSS1 blind: makes copies of the three lanes' blind programs that take LOGMSTAR from a saved array (MSS1B_LM; the weighed
galaxies of KND1 from MSS1B_LMW) and write everything into MSS1B_TMP. Each replacement must occur the stated number of times.
The physics and statistics of the programs are untouched. Two processes instead of four; the draws do not depend on that."""
import os, re
HERE=os.path.dirname(os.path.abspath(__file__)); L=os.path.join(HERE,"..","..")
def make(src,dst,reps):
    s=open(os.path.join(L,src),encoding="utf-8").read()
    s=re.sub(r'"KND1B_TMP", "[^"]*"','"KND1B_TMP", "SCRATCH"',s)     # the default scratch path of the original
    for a,b,n in reps:
        assert s.count(a)==n,(src,a,s.count(a)); s=s.replace(a,b)
    open(os.path.join(HERE,dst),"w",encoding="utf-8").write(s)
make("RBS1_red_blue_satellite_speeds/blind_repeat/rbs1_blind.py","copy_rbs1.py",[
 ('import numpy as np\n','import numpy as np\nLM=np.load(os.environ["MSS1B_LM"])   # MSS1: star masses\n',1),
 ('''"APP_MAG_R","G_R")}''','''"APP_MAG_R","G_R")}; c["LOGMSTAR"]=LM''',1),
 ('np.asarray(d["LOGMSTAR"])[me]','LM[me]',1),
 ('os.environ.get("RBS1B_CACHE",os.path.join(tempfile.gettempdir(),"rbs1_blind_cache"))','os.environ["MSS1B_TMP"]',1),
 ('open(os.path.join(HERE,"rbs1_blind.json"),"w")','open(os.path.join(CACHE,"rbs1_blind.json"),"w")',1),('Pool(4)','Pool(2)',4)])
make("KND1_what_kind/blind_repeat/knd1_blind.py","copy_knd1.py",[
 ('os.environ.get("KND1B_TMP", "SCRATCH")','os.environ["MSS1B_TMP"]',1),
 ('os.path.join(HERE, "knd1_blind.out"), os.path.join(HERE, "knd1_blind.json")','os.path.join(TMP, "knd1_blind.out"), os.path.join(TMP, "knd1_blind.json")',1),
 ('"G_R", "LOGMSTAR"]}\n','"G_R", "LOGMSTAR"]}\n    g["LOGMSTAR"] = np.load(os.environ["MSS1B_LM"]); LMW = np.load(os.environ.get("MSS1B_LMW", os.environ["MSS1B_LM"]))   # MSS1\n',1),
 ('mM=g["LOGMSTAR"][dd]','mM=LMW[dd]',1),('Pool(4)','Pool(2)',1)])
make("LVM1_light_and_motion/blind_repeat/lvm1_blind.py","copy_lvm1.py",[
 ('os.environ.setdefault(k, "4")','os.environ.setdefault(k, "1")',1),
 ('TMP = Path(os.environ.get("LVM1B_TMP", tempfile.gettempdir() + "/lvm1b"))','TMP = Path(os.environ["MSS1B_TMP"]); LM = np.load(os.environ["MSS1B_LM"])',1),
 ('"Z_ASSIGNED_FLAG", "QUIESCENT", "LOGMSTAR")]\n','"Z_ASSIGNED_FLAG", "QUIESCENT", "LOGMSTAR")]; lm = LM.copy()\n',1),
 ('"DEC", "Z", "LOGMSTAR", "Z_ASSIGNED_FLAG")]\n','"DEC", "Z", "LOGMSTAR", "Z_ASSIGNED_FLAG")]; lm = LM.copy()\n',1),
 ('SLN = {k:','if os.environ.get("MSS1B_N"):            # MSS1: N from the speeds, measured again\n    _n = json.load(open(os.environ["MSS1B_N"])); N_HAND, RANGE = _n["N_HAND"], _n["RANGE"]\nSLN = {k:',1),
 ('HERE / "lvm1_blind.json"','TMP / "lvm1_blind.json"',3),('workers=4','workers=1',2)])
