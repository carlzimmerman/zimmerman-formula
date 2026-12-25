"""Shared constants and the law. Written for the second program only."""
import os, sys, numpy as np
HERE=os.path.dirname(os.path.abspath(__file__))
REPO=os.path.abspath(os.path.join(HERE,'..','..','..'))
BIG=os.path.join(REPO,'_external_data','wbm17_second')
WB=os.path.join(REPO,'real_research','data','widebinaries')
GMS=1.32712440018e20; KAU=1.495978707e14; PC=3.0856775814913673e16
K=4.740470464                      # km/s per (mas/yr * kpc)
A0={'canonical':9.36e-11,'alt':1.13e-10}
TARGET={'canonical':1.1614,'alt':1.1917}
GEXT=1.9*9.36e-11
def y_ext(a0): return 0.5*(-1+np.sqrt(1+4*(GEXT/a0)**2))
def boost(g,foot,beta):
    a0=A0[foot]; yE=y_ext(a0)
    return 1+beta*(TARGET[foot]-1)*yE/(yE+g/a0)
# main-sequence absolute G against mass (round numbers of the usual dwarf sequence, my own table)
_MG=np.array([0.9,1.9,2.6,3.4,4.3,4.65,5.6,6.05,6.9,7.7,8.2,8.9,9.5,10.4,11.7,13.6,15.0])
_MS=np.array([2.3,1.86,1.61,1.33,1.08,1.0,.88,.82,.70,.63,.57,.50,.44,.36,.23,.16,.11])
def mass_of_MG(M): return np.exp(np.interp(M,_MG,np.log(_MS)))
