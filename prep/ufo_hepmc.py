#!/usr/bin/env python3
"""Showered HepMC3 events of the FeynRules quirk models (any mix of the channels dy, w, nn) -> one recoil-selected sample per channel for the transport.
 0 each event goes to its channel by the final-state quirk pair: two charged = dy, one charged + one neutral = w, two neutral = nn
 1 final-state quirks are remapped to the transport ids: charge -1 -> +17, charge +1 -> -17, the neutral partner of a charged quirk takes the opposite
   sign of it (18 / -18), a neutral pair keeps its own sign; the multiplet component (Q1/Q2) is dropped (degenerate, same transport)
 2 events are renumbered 1..N per channel over all input files (key linking jets/MET file and transport output)
 3 keep pair pT > --pt (GeV) and min(|eta| of q1, q2, pair) <= 2.5
Writes <out>/rec_<ch>.hepmc3 and rec_<ch>.log ('wrote N events, sigma = X pb': N = events of the channel read BEFORE the filter; sigma = total GenCrossSection weighted over the files
x N_ch / N_total, i.e. unit-weight events: every event carries sigma_total / N_total in all channels). The log compares each sigma with the LO 0-jet value of data/ufo_sigma_K.csv (sanity only).
Input: HepMC3 Asciiv3 (gz allowed), unit weights, quirks status 1 with the FeynRules ids or the generation ids 9900802/812 (doublet), 9900822/832/842 (triplet), mass in the particle line = M.
GenCrossSection must be the post-matching cross section in pb; if the file does not carry it, pass --sigma-pb (total, pb). Fails on anything else.
usage: ufo_hepmc.py <M GeV> <out dir> [--pt 180] [--sigma-pb X] in.hepmc3[.gz] ...      self-test: ufo_hepmc.py --test"""
import sys, os, csv, gzip, math, collections, tempfile
# charge of each (anti)particle: FeynRules ids and the generation ids that avoid SM id collisions (triplet q1+, q2-; doublet qd+)
CH = {9000111: 1, 9000113: -1, 9000211: 1, 9900822: 1, 9900842: -1, 9900802: 1}; CH.update({-p: -c for p, c in list(CH.items())})
NEU = {9000112, 9000212, 9900832, 9900812}; NEU |= {-p for p in NEU}                         # triplet q0, doublet qd0
DOUBLET = {9000211, 9000212, 9900802, 9900812}

def pair_ids(fin):
    """fin: [(line index, pdg)] of the final-state quirks of one event -> {line index: transport id}"""
    chg = [(k, p) for k, p in fin if p in CH]; neu = [(k, p) for k, p in fin if p in NEU]
    assert len(fin) == 2 == len(chg) + len(neu), f'expected one quirk pair, got {[p for _, p in fin]}'
    new = {k: (-17 if CH[p] > 0 else 17) for k, p in chg}                                   # +17 has charge -1 in the transport
    for k, p in neu: new[k] = (18 if new[chg[0][0]] < 0 else -18) if chg else (18 if p > 0 else -18)
    return new

def eta(px, py, pz): pt = math.hypot(px, py); return math.asinh(pz / pt) if pt > 0 else math.copysign(99., pz)

def process(ev, M, pt_min):
    """remap the quirks of one event in place; returns (kept, mass_ok, channel, multiplet)"""
    fin = [(k, int(l.split()[3])) for k, l in enumerate(ev) if l.startswith('P ') and int(l.split()[3]) in CH.keys() | NEU and l.split()[-1] == '1']
    new = pair_ids(fin); mom = []; mass_ok = True; pmap = {p: new[k] for k, p in fin}          # pdg -> transport id, also applied to the status != 1 copies
    for k, l in enumerate(ev):
        t = l.split()
        if l.startswith('P ') and int(t[3]) in pmap:
            if k in new: mass_ok &= abs(float(t[8]) - M) < 0.5; mom.append([float(x) for x in t[4:7]])
            t[3] = str(pmap[int(t[3])]); ev[k] = ' '.join(t) + '\n'
    px, py, pz = (mom[0][i] + mom[1][i] for i in range(3))
    keep = math.hypot(px, py) >= pt_min and min(abs(eta(*mom[0])), abs(eta(*mom[1])), abs(eta(px, py, pz))) <= 2.5
    return keep, mass_ok, ('nn', 'w', 'dy')[sum(p in CH for _, p in fin)], 'doublet' if abs(fin[0][1]) in DOUBLET else 'triplet'

def convert(M, out, pt_min, fins, sigma_pb=None):
    os.makedirs(out, exist_ok=True)
    outs = {}; n = collections.Counter(); kept = collections.Counter(); ids = collections.defaultdict(collections.Counter); reps = set(); xs = []; header = []
    for fin in fins:
        nf = 0; sig = None; ev = None; head = True
        with (gzip.open if fin.endswith('.gz') else open)(fin, 'rt') as f:
            for l in f:
                if head and l.startswith('HepMC::IO_GenEvent'): raise SystemExit(f'{fin}: HepMC2; convert to HepMC3 Asciiv3 first (prep/hepmc2to3.py)')
                if l.startswith('E ') or l.startswith('HepMC::Asciiv3-END'):
                    if ev is not None:
                        keep, mass_ok, ch, rep = process(ev, M, pt_min); assert mass_ok, f'{fin}: quirk mass differs from M={M}'; reps.add(rep); assert len(reps) == 1, f'mixed multiplets {reps}'
                        n[ch] += 1                                                                # renumber within the channel
                        if keep:
                            if ch not in outs: outs[ch] = open(f'{out}/rec_{ch}.hepmc3', 'w'); outs[ch].writelines(header)
                            t = ev[0].split(); t[1] = str(n[ch]); ev[0] = ' '.join(t) + '\n'; outs[ch].writelines(ev); kept[ch] += 1
                            ids[ch][tuple(sorted(int(x.split()[3]) for x in ev if x.startswith('P ') and abs(int(x.split()[3])) in (17, 18) and x.split()[-1] == '1'))] += 1
                        ev = None
                    if l.startswith('HepMC::Asciiv3-END'): break
                    head = False; nf += 1; ev = [l]
                elif ev is None:
                    if not xs and head: header.append(l)                                          # header of the first file only
                else:
                    ev.append(l)
                    if l.startswith('A 0 GenCrossSection'): sig = float(l.split()[3])             # pb, running estimate: the last event holds the final one
        assert nf and (sig is not None or sigma_pb), f'{fin}: no events or no GenCrossSection attribute (use --sigma-pb)'
        xs.append((nf, sig))
    for o in outs.values(): o.write('HepMC::Asciiv3-END_EVENT_LISTING\n'); o.close()
    N = sum(n.values()); rep = reps.pop()
    sg = sigma_pb if sigma_pb else sum(a * b for a, b in xs) / N; spread = 0. if sigma_pb else max(b for _, b in xs) / min(b for _, b in xs) - 1
    lo = {r['ch']: float(r['sigma_LO_fb']) for r in csv.DictReader(open(f'{os.path.dirname(os.path.abspath(__file__))}/../data/ufo_sigma_K.csv')) if r['rep'] == rep and int(r['M_GeV']) == int(M)}
    print(f'{rep}: {N} events, total sigma = {sg:.4e} pb' + (f'  WARNING: sigma differs by {spread:.0%} between files' if spread > .05 else ''))
    for ch in n:
        s_ch = sg * n[ch] / N; ref = {'triplet': 2., 'doublet': 1.}[rep] * lo[ch] * 1e-3 if ch in lo else None      # triplet table = one Dirac state
        msg = f'{ch}: {n[ch]} events, sigma = {s_ch:.4e} pb, kept {kept[ch]}, ids {dict(ids[ch])}' + (f', sigma / sigma_LO(0j) = {s_ch / ref:.2f}' + ('  WARNING: outside 0.7-1.6, check GenCrossSection' if not .7 < s_ch / ref < 1.6 else '') if ref else '')
        open(f'{out}/rec_{ch}.log', 'w').write(f'wrote {n[ch]} events, sigma = {s_ch:.6e} pb\nkept {kept[ch]}\nids {dict(ids[ch])}\ntotal sigma {sg:.6e} pb over {N} events, spread between files {spread:.1%}\n' + (f'sigma / sigma_LO(0j) = {s_ch / ref:.3f}\n' if ref else ''))
        print(msg)

def selftest():
    P = lambda i, pdg, px, py, pz, m=500.: f'P {i} 0 {pdg} {px} {py} {pz} 600.0 {m} 1\n'
    ev = lambda *q: ['E 1 1 9\n', 'A 0 GenCrossSection 1.5e-02 0.0 -1 -1\n'] + [P(i + 1, *a) for i, a in enumerate(q)] + ['P 9 0 2212 0 0 6500 6500 0.938 4\n']
    ids = lambda e: sorted(int(l.split()[3]) for l in e if l.startswith('P ') and abs(int(l.split()[3])) in (17, 18))
    for q, want, ch in [(((9000211, 300, 0, 10), (-9000211, 200, 0, -10)), [-17, 17], 'dy'), (((9000211, 300, 0, 10), (-9000212, 200, 0, 10)), [-17, 18], 'w'),
                    (((-9000111, 300, 0, 10), (9000112, 200, 0, 10)), [-18, 17], 'w'), (((9000212, 300, 0, 10), (-9000212, 200, 0, 10)), [-18, 18], 'nn'),
                    (((9000113, 300, 0, 10), (-9000113, 200, 0, -10)), [-17, 17], 'dy'), (((9000113, 300, 0, 10), (-9000112, 200, 0, 10)), [-18, 17], 'w'),
                    (((-9000113, 300, 0, 10), (9000112, 200, 0, 10)), [-17, 18], 'w'),
                    (((9900802, 300, 0, 10), (-9900812, 200, 0, 10)), [-17, 18], 'w'), (((9900842, 300, 0, 10), (-9900832, 200, 0, 10)), [-18, 17], 'w'),   # generation ids
                    (((9900822, 300, 0, 10), (-9900822, 200, 0, -10)), [-17, 17], 'dy')]:
        e = ev(*q); keep, ok, c, rep = process(e, 500., 180.); assert keep and ok and ids(e) == want and c == ch, (q, ids(e), c)
    assert process(ev((9900802, 300, 0, 10), (-9900812, 200, 0, 10)), 500., 0.)[3] == 'doublet' and process(ev((9900822, 300, 0, 10), (-9900832, 200, 0, 10)), 500., 0.)[3] == 'triplet'
    assert not process(ev((9000211, 50, 0, 10), (-9000211, 50, 0, -10)), 500., 180.)[0]                       # pair pT = 100 < 180
    assert not process(ev((9000211, 300, 0, 4000), (-9000211, 300, 0, 4000)), 500., 180.)[0]                  # all |eta| > 2.5
    assert not process(ev((9000211, 300, 0, 10), (-9000211, 200, 0, -10)), 400., 180.)[1]                    # mass mismatch flagged
    try: process(ev((9000211, 300, 0, 10), (9000111, 5, 0, 10), (-9000112, 1, 0, 1)), 500., 0.); raise SystemExit('3 quirks accepted')
    except AssertionError: pass
    d = tempfile.mkdtemp(); fs = []; mix = [((9900802, 300, 0, 10), (-9900802, 200, 0, 10)), ((9900802, 300, 0, 10), (-9900812, 200, 0, 10)), ((9900812, 300, 0, 10), (-9900812, 200, 0, 10)),
                                            ((9900802, 300, 0, 10), (-9900812, 200, 0, 10))]            # dy, w, nn, w; second pair of each file fails nothing
    for k in range(2):                                                                                          # two files, same event numbers: must be renumbered per channel
        fs.append(f'{d}/in{k}.hepmc3'); open(fs[-1], 'w').write('HepMC::Version 3.03.00\nHepMC::Asciiv3-START_EVENT_LISTING\n' + ''.join(''.join(ev(*q, )) for q in mix) + 'HepMC::Asciiv3-END_EVENT_LISTING\n')
    convert(500., d, 180., fs); rd = lambda c: open(f'{d}/rec_{c}.hepmc3').read(); lg = lambda c: open(f'{d}/rec_{c}.log').read()
    assert [l.split()[1] for l in rd('w').splitlines() if l.startswith('E ')] == list('1234') and [l.split()[1] for l in rd('dy').splitlines() if l.startswith('E ')] == list('12')
    assert rd('w').count('START_EVENT') == 1 and 'wrote 4 events, sigma = 7.500000e-03 pb' in lg('w') and 'wrote 2 events, sigma = 3.750000e-03 pb' in lg('dy') and 'wrote 2 events, sigma = 3.750000e-03 pb' in lg('nn')
    print('self-test OK')

if __name__ == '__main__':
    if sys.argv[1] == '--test': selftest()
    else:
        a = sys.argv[1:]; pt = 180.; sp = None
        if '--pt' in a: i = a.index('--pt'); pt = float(a[i + 1]); del a[i:i + 2]
        if '--sigma-pb' in a: i = a.index('--sigma-pb'); sp = float(a[i + 1]); del a[i:i + 2]
        convert(float(a[0]), a[1], pt, a[2:], sp)
