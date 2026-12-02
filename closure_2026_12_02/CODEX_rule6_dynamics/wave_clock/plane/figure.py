"""Plot delivered stocks and the independently measured Husimi boundary."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE/name).read_text())


def main():
    epochs = [5.,6.,8.,10.]
    sheet = read("sheet.json")["rows"]["reference"]
    waves = read("e0005.json")["rows"]
    free = read("free.json")["rows"]
    rows = read("husimi_e0005.json")["rows"]["10.0"]
    fig, (left,right) = plt.subplots(1,2,figsize=(9.8,4.1),constrained_layout=True)
    for dataset,i,label,color,style in [
        (sheet,0,"Cold sheet","#171c31","o-"),
        (waves,0,"Wave, raw aperture","#047e82","x--"),
        (waves,2,"Wave, smoothed density","#4267a8","s:"),
        (free,0,"Wave, gravity off","#a26d24","^-."),
    ]:
        values = [100*dataset[str(a)]["smoothed_mass_R3"][i] for a in epochs]
        left.plot(epochs,values,style,label=label,color=color,ms=5.3)
    left.set(xlabel="Scale factor / first-collapse scale factor",
             ylabel="Box charge within the sheet’s third fold (%)",
             title="Mass delivery",xticks=epochs,ylim=(0,49))
    left.legend(frameon=False,fontsize=9,loc="upper left")
    for factor,s,color in zip((0.5,1.,2.),("o-","s-","^-"),("#047e82","#4267a8","#a26d24")):
        picks = [r for r in rows if r["factor"]==factor]
        x = [r["prominence"]*100 for r in picks]
        y = [r["first_seven_after_one_three_five"] for r in picks]
        right.plot(x,y,s,color=color,label=rf"$\sigma_x={factor:g}\sqrt{{\epsilon}}$",ms=5.3)
    r3=sheet["10.0"]["folds"][2]["radius"]
    right.axhline(r3,color="#171c31",linestyle=":",lw=1.5,label="Material fold")
    right.set(xlabel="Peak prominence (% of local maximum)",ylabel="Wave-inferred radius",
              title="Boundary inferred from wave peaks at a = 10",xscale="log",ylim=(0,.36))
    right.set_xticks([.5,2,5,10,20],labels=["0.5","2","5","10","20"])
    right.legend(frameon=False,fontsize=9,loc="upper right")
    for ax in (left,right):
        ax.spines[["top","right"]].set_visible(False)
        ax.grid(axis="y",alpha=.18)
    fig.savefig(HERE/"delivery.png",dpi=165)
    plt.close(fig)


if __name__=="__main__":
    main()
