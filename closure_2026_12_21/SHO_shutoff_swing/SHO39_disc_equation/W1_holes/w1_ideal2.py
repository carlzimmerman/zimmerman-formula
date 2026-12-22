"""W1: ideal shapes of the fifth-dimension companion family. python3 w1_ideal2.py > w1_ideal2.out"""
import w1_lib as W, w1_ideal as D
for n,e in [("companion th=.75",W.comp5(.75)),("companion th=.5",W.comp5(.5)),("companion th=0",W.comp5(0.)),("companion geo th=.5",W.comp5(.5,"geo")),("companion geo th=-1",W.comp5(-1.,"geo")),("companion geo th=2",W.comp5(2.,"geo"))]:
    D.show(n,e,ys=(.003,.3)); D.show(n,e,ys=(.003,),kinds=("kuz",))
