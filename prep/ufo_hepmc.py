#!/usr/bin/env python3
"""Showered HepMC3 events of one production channel (dy, w, nn) of the FeynRules quirk models -> recoil-selected sample for the transport.
 1 final-state quirks are remapped to the transport ids: charge -1 -> +17, charge +1 -> -17, the neutral partner of a charged quirk takes the opposite
   sign of it (18 / -18), a neutral pair keeps its own sign; the multiplet component (Q1/Q2) is dropped (degenerate, same transport)
 2 events are renumbered 1..N over all input files (key linking jets/MET file and transport output)
 3 keep pair pT > --pt (GeV) and min(|eta| of q1, q2, pair) <= 2.5
Writes <out>/rec_<ch>.hepmc3 and rec_<ch>.log ('wrote N events, sigma = X pb': N = events read BEFORE the filter, sigma = GenCrossSection weighted over files).
Input: HepMC3 Asciiv3 (gz allowed), quirks status 1 with the model ids, mass in the particle line = M. Fails on anything else.
usage: ufo_hepmc.py <M GeV> <out dir> <ch> [--pt 180] in.hepmc3[.gz] ...      self-test: ufo_hepmc.py --test"""
import sys, gzip, math, collections, tempfile
CH = {9000111: 1, -9000111: -1, 9000113: -1, -9000113: 1, 9000211: 1, -9000211: -1}        # triplet q1+, q2-; doublet qd+ (charge of the (anti)particle)
NEU = {9000112, -9000112, 9000212, -9000212}                                                 # triplet q0, doublet qd0

def pair_ids(fin):
    """fin: [(line index, pdg)] of the final-state quirks of one event -> {line index: transport id}"""
    chg = [(k, p) for k, p in fin if p in CH]; neu = [(k, p) for k, p in fin if p in NEU]
    assert len(fin) == 2 == len(chg) + len(neu), f'expected one quirk pair, got {[p for _, p in fin]}'
    new = {k: (-17 if CH[p] > 0 else 17) for k, p in chg}                                   # +17 has charge -1 in the transport
    for k, p in neu: new[k] = (18 if new[chg[0][0]] < 0 else -18) if chg else (18 if p > 0 else -18)
    return new

def eta(px, py, pz): pt = math.hypot(px, py); return math.asinh(pz / pt) if pt > 0 else math.copysign(99., pz)

def process(ev, M, pt_min):
    """remap the quirks of one event in place; returns (kept, mass_ok)"""
    fin = [(k, int(l.split()[3])) for k, l in enumerate(ev) if l.startswith('P ') and int(l.split()[3]) in CH.keys() | NEU and l.split()[-1] == '1']
    new = pair_ids(fin); mom = []; mass_ok = True; pmap = {p: new[k] for k, p in fin}          # pdg -> transport id, also applied to the status != 1 copies
    for k, l in enumerate(ev):
        t = l.split()
        if l.startswith('P ') and int(t[3]) in pmap:
            if k in new: mass_ok &= abs(float(t[8]) - M) < 0.5; mom.append([float(x) for x in t[4:7]])
            t[3] = str(pmap[int(t[3])]); ev[k] = ' '.join(t) + '\n'
    px, py, pz = (mom[0][i] + mom[1][i] for i in range(3))
    keep = math.hypot(px, py) >= pt_min and min(abs(eta(*mom[0])), abs(eta(*mom[1])), abs(eta(px, py, pz))) <= 2.5
    return keep, mass_ok

def convert(M, out, ch, pt_min, fins):
    o = open(f'{out}/rec_{ch}.hepmc3', 'w'); n = kept = 0; xs = []; ids = collections.Counter()
    for fin in fins:
        nf = 0; sig = None; ev = None; head = True
        with (gzip.open if fin.endswith('.gz') else open)(fin, 'rt') as f:
            for l in f:
                if head and l.startswith('HepMC::IO_GenEvent'): raise SystemExit(f'{fin}: HepMC2; convert to HepMC3 Asciiv3 first')
                if l.startswith('E ') or l.startswith('HepMC::Asciiv3-END'):
                    if ev is not None:
                        keep, mass_ok = process(ev, M, pt_min); assert mass_ok, f'{fin}: quirk mass differs from M={M}'
                        if keep: o.writelines(ev); kept += 1; ids[tuple(sorted(int(x.split()[3]) for x in ev if x.startswith('P ') and abs(int(x.split()[3])) in (17, 18) and x.split()[-1] == '1'))] += 1
                        ev = None
                    if l.startswith('HepMC::Asciiv3-END'): break
                    head = False; n += 1; nf += 1; t = l.split(); t[1] = str(n); ev = [' '.join(t) + '\n']
                elif ev is None:
                    if not xs and head: o.write(l)                                           # header of the first file only
                else:
                    ev.append(l)
                    if l.startswith('A 0 GenCrossSection'): sig = float(l.split()[3])        # pb, running estimate: the last event holds the final one
        assert nf and sig is not None, f'{fin}: no events or no GenCrossSection attribute'
        xs.append((nf, sig))
    o.write('HepMC::Asciiv3-END_EVENT_LISTING\n'); o.close()
    sg = sum(a * b for a, b in xs) / n; spread = max(b for _, b in xs) / min(b for _, b in xs) - 1
    open(f'{out}/rec_{ch}.log', 'w').write(f'wrote {n} events, sigma = {sg:.6e} pb\nkept {kept}\nids {dict(ids)}\nsigma spread between files {spread:.1%}\n')
    print(f'{n} events read, {kept} kept, sigma = {sg:.4e} pb, ids {dict(ids)}' + (f'  WARNING: sigma differs by {spread:.0%} between files' if spread > .05 else ''))

def selftest():
    P = lambda i, pdg, px, py, pz, m=500.: f'P {i} 0 {pdg} {px} {py} {pz} 600.0 {m} 1\n'
    ev = lambda *q: ['E 1 1 9\n', 'A 0 GenCrossSection 1.5e-02 0.0 -1 -1\n'] + [P(i + 1, *a) for i, a in enumerate(q)] + ['P 9 0 2212 0 0 6500 6500 0.938 4\n']
    for q, want in [(((9000211, 300, 0, 10), (-9000211, 200, 0, -10)), [-17, 17]), (((9000211, 300, 0, 10), (-9000212, 200, 0, 10)), [-17, 18]),
                    (((-9000111, 300, 0, 10), (9000112, 200, 0, 10)), [-18, 17]), (((9000212, 300, 0, 10), (-9000212, 200, 0, 10)), [-18, 18]),
                    (((9000113, 300, 0, 10), (-9000113, 200, 0, -10)), [-17, 17]), (((9000113, 300, 0, 10), (-9000112, 200, 0, 10)), [-18, 17]),
                    (((-9000113, 300, 0, 10), (9000112, 200, 0, 10)), [-17, 18])]:
        e = ev(*q); keep, ok = process(e, 500., 180.); assert keep and ok and sorted(int(l.split()[3]) for l in e if l.startswith('P ') and abs(int(l.split()[3])) in (17, 18)) == want
    assert not process(ev((9000211, 50, 0, 10), (-9000211, 50, 0, -10)), 500., 180.)[0]                       # pair pT = 100 < 180
    assert not process(ev((9000211, 300, 0, 4000), (-9000211, 300, 0, 4000)), 500., 180.)[0]                  # all |eta| > 2.5
    assert not process(ev((9000211, 300, 0, 10), (-9000211, 200, 0, -10)), 400., 180.)[1]                    # mass mismatch flagged
    try: process(ev((9000211, 300, 0, 10), (9000111, 5, 0, 10), (-9000112, 1, 0, 1)), 500., 0.); raise SystemExit('3 quirks accepted')
    except AssertionError: pass
    d = tempfile.mkdtemp(); fs = []
    for k in range(2):                                                                                          # two files, same event numbers: must be renumbered
        fs.append(f'{d}/in{k}.hepmc3'); open(fs[-1], 'w').write('HepMC::Version 3.03.00\nHepMC::Asciiv3-START_EVENT_LISTING\n' + ''.join(''.join(ev((9000211, 300, 0, 10), (-9000212, 200, 0, 10))) for _ in range(3)) + 'HepMC::Asciiv3-END_EVENT_LISTING\n')
    convert(500., d, 'w', 180., fs); t = open(f'{d}/rec_w.hepmc3').read()
    assert [l.split()[1] for l in t.splitlines() if l.startswith('E ')] == list('123456') and t.count('START_EVENT') == 1 and 'wrote 6 events, sigma = 1.500000e-02 pb' in open(f'{d}/rec_w.log').read()
    print('self-test OK')

if __name__ == '__main__':
    if sys.argv[1] == '--test': selftest()
    else:
        a = sys.argv[1:]; pt = 180.
        if '--pt' in a: i = a.index('--pt'); pt = float(a[i + 1]); del a[i:i + 2]
        convert(float(a[0]), a[1], a[2], pt, a[3:])
