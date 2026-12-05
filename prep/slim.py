#!/usr/bin/env python3
"""Slim a prepared rec_*.hepmc3 to what transport reads: slim.py in.hepmc3 out.hepmc3
Keeps per event: number, weight, GenCrossSection, and the status-1 quirks (17/18) with their production vertex."""
import sys
def parse(path):
    ev = None
    for l in open(path):
        if l.startswith('E '):
            if ev: yield ev
            ev = {'E': l.split()[1], 'W': '', 'A': '', 'V': {}, 'P': []}
        elif ev is None: continue
        elif l.startswith('W '): ev['W'] = l
        elif l.startswith('A 0 GenCrossSection'): ev['A'] = l
        elif l.startswith('V '): f = l.split(); ev['V'][f[1]] = l[l.index('@'):].rstrip() if '@' in l else ''  # no position = origin
        elif l.startswith('P ') and l.split()[-1] == '1' and abs(int(l.split()[3])) in (17, 18): ev['P'].append(l.split())
    if ev: yield ev
def main(fin, fout):
    n = 0
    with open(fout, 'w') as o:
        for l in open(fin):   # file header = everything before the first event
            if l.startswith('E '): break
            o.write(l)
        for ev in parse(fin):
            vs = {}
            for p in ev['P']: vs.setdefault(p[2], len(vs) + 1)
            o.write(f"E {ev['E']} {len(vs)} {len(vs) + len(ev['P'])}\nU GEV MM\n{ev['W']}{ev['A']}")
            # the reader needs an incoming particle per vertex: a dummy (status 4, ignored by transport)
            for v, k in vs.items(): o.write(f"V -{k} 0 [{k}] {ev['V'][v]}\n")
            for k in vs.values(): o.write(f"P {k} 0 21 0 0 0 0 0 4\n")
            for i, p in enumerate(ev['P'], len(vs) + 1): o.write(f"P {i} -{vs[p[2]]} {' '.join(p[3:])}\n")
            n += 1
        o.write('HepMC::Asciiv3-END_EVENT_LISTING\n')
    print(n, 'events ->', fout)
if __name__ == '__main__': main(*sys.argv[1:3])
