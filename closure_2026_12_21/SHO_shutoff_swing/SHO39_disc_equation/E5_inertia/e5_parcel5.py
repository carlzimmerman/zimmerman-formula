"""E5: the parcel reading without the five galaxies whose gas correction is so large that it was clipped; and where its loss comes from."""
import e5_mi as M
F=M.F; O5=["CamB","NGC3741","NGC6789","UGC04483","UGCA442"]; t=M.table("parcel"); c={}; tt=lambda x:c.setdefault(x["n"],t(x)) if x["n"] not in c else c[x["n"]]
r=M.Y.score("E5 parcel, less 5 small galaxies",tt,"E5 inertia","none; s 10 km/s",log="E5",samples=("clean","clean inside","beyond"),gal=[n for n in F.names("A") if n not in O5],nb=300)
e=r["beyond"]["each"]; print("beyond, largest losses",sorted(((round(v,1),n) for n,v in e.items()))[:6],"gains",sorted(((round(v,1),n) for n,v in e.items()))[::-1][:4])
