"""the best member under the smooth-disc health limit on the two samples not yet scored (low m^2, strength -1.5)"""
import sys; sys.argv=["e2_score.py","rough"]
import e2_score as E
E.B.B=[("low","m^2"),("low","m"),("lp","G2")]; E.TAG="lp"; E.go({("low","m^2"):-1.5},samples=("clean inside","all"))
