"""Test fixed-coordinate persistence of seven wave peaks at seventeen snapshots."""
import argparse
import itertools
import json
import math

import numpy as np

from experiment import AI, HERE, WAVES
from husimi import PROMINENCES, WIDTHS, count_spectra
from solver import PI, Wave, steps


def intervals(mask, positions):
    offset = 0
    intervals_found = []
    for key, group in itertools.groupby(mask):
        end = offset + sum(1 for _ in group) - 1
        if key:
            intervals_found.append([positions[offset],positions[end]])
        offset = end + 1
    return intervals_found


def run(refine=False):
    eps,n,dlog = WAVES["e0005"]
    wave = Wave(n, AI, eps)
    if refine:
        dlog /= 2
    epochs = np.linspace(6.,10.,17)
    grid = 4096 if refine else 2048
    outer = 0.16 if refine else 0.5
    factors = (0.5,) if refine else WIDTHS
    positions = np.arange(1+math.floor(outer*grid/PI))*PI/grid
    consistent = np.full((len(factors),len(PROMINENCES),len(positions)),True)
    widths = np.zeros((len(epochs),len(factors),len(PROMINENCES)))
    masks = np.zeros((len(epochs),*consistent.shape),dtype=bool)
    start = AI
    for t, a in enumerate(epochs):
        for coefficients in steps(start,a,dlog):
            wave.step(*coefficients)
        for i,factor in enumerate(factors):
            counts = count_spectra(wave,factor*math.sqrt(eps),positions)
            mask = counts==7
            masks[t,i] = mask
            consistent[i] &= mask
            for j, present in enumerate(mask):
                widths[t,i,j] = max((b-a for a,b in intervals(present,positions)),default=0.)
        start = a
        print(a,flush=True)
    summary = []
    for i,factor in enumerate(factors):
        for j,p in enumerate(PROMINENCES):
            # Report the longest fixed-radius seven-peak interval across all
            # consecutive sub-ranges. Two neighboring sites resolve a width.
            longest = None
            for length in range(len(epochs),0,-1):
                ties = []
                for begin in range(len(epochs)-length+1):
                    common = np.all(masks[begin:begin+length,i,j],axis=0)
                    bands = [item for item in intervals(common,positions) if item[1]>item[0]]
                    if bands:
                        ties.append(dict(first=epochs[begin],last=epochs[begin+length-1],bands=bands))
                if ties:
                    longest = dict(samples=length,ties=ties)
                    break
            summary.append(dict(factor=factor,prominence=p,fixed=intervals(consistent[i,j],positions),
                                fixed_late_half=intervals(np.all(masks[epochs>=8,i,j],axis=0),positions),
                                largest_width_by_epoch=widths[:,i,j].tolist(),
                                longest_resolved_fixed_runs=longest))
    data = dict(epsilon=eps,dlog=dlog,epochs=epochs.tolist(),sample_spacing=PI/grid,
                outermost_coordinate=positions[-1],summary=summary)
    dest = "persistence_refined.json" if refine else "persistence.json"
    (HERE/dest).write_text(json.dumps(data,indent=2)+"\n")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refine",action="store_true")
    run(parser.parse_args().refine)
