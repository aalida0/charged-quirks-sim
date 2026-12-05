#!/usr/bin/env python3
"""HepMC2 (IO_GenEvent) -> HepMC3 Asciiv3, keeps the C-line cross section (pb): hepmc2to3.py in.hepmc out.hepmc3"""
import sys, pyhepmc
n = 0
with pyhepmc.open(sys.argv[1]) as f, pyhepmc.open(sys.argv[2], 'w') as o:
    for ev in f: o.write(ev); n += 1
assert n, f'{sys.argv[1]}: no events read'  # empty read = wrong format or truncated file
print(n, 'events ->', sys.argv[2])
