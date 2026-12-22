"""R2: D1's mass changes (molecular gas, thicker stars, gradients, gas beyond the last point, layer) solved for sets B and X too. Mass models only, no speeds. python3 r2_mass.py K (every 3rd galaxy from K) -> parts/mass_GAL.npz"""
import sys,os; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(H,"..","D1_data_red_team")); sys.dont_write_bytecode=True
import d1_core as D; D.HERE=H
import d1_mass as M
if __name__=="__main__":
    for n in D.F.names("BX")[int(sys.argv[1])::3]:
        try: M.run(n)
        except Exception as e: print("failed",n,repr(e),flush=True)
