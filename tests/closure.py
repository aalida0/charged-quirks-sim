#!/usr/bin/env python3
"""Closure checks of one prepared + transported sample set (channels dy, w), exit code 1 if one fails:
 1 generated sigma = multiplicity x sigma_LO of data/ufo_sigma_K.csv (triplet 2: both Dirac charge states, doublet 1), +-3%
 2 final-state ids of the transport output: dy (-17, 17), w (-17, 18) or (-18, 17), nothing else
 3 decayed charged quirks per event: dy 2, w 1 (> 98% of events; the rest escape or time out)
 4 transport ctau and dm = the data/ms_params.txt row
 5 doublet nn (no transport): sigma as in 1 and final-state ids (-18, 18) in rec_nn.hepmc3
--matched (MLM 0+1j samples): sigma is post-matching, so check 0.7 < sigma / sigma_LO(0j) < 1.6 instead of +-3%
usage: closure.py <sample dir> <triplet|doublet> <M> [Lambda_eV=100] [--matched]"""
import sys, os, re, glob, collections, numpy as np, uproot
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'analysis')); from common import params
MATCHED = '--matched' in sys.argv; sys.argv = [a for a in sys.argv if a != '--matched']
okr = lambda r: .7 < r < 1.6 if MATCHED else abs(r - 1) < .03
base, rep, M = sys.argv[1], sys.argv[2], int(sys.argv[3]); L = sys.argv[4] if len(sys.argv) > 4 else '100'
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data'); bad = 0
def check(ok, msg):
    global bad; bad += not ok; print(('PASS ' if ok else 'FAIL ') + msg)
import csv; lo = {r['ch']: float(r['sigma_LO_fb']) for r in csv.DictReader(open(f'{D}/ufo_sigma_K.csv')) if r['rep'] == rep and int(r['M_GeV']) == M}
dm, ct = params(D)[(M, rep)]
for ch, want, okset in (('dy', 2, {(-17, 17)}), ('w', 1, {(-17, 18), (-18, 17)})):
    sg = float(re.search(r'sigma = ([\d.eE+-]+) pb', open(f'{base}/M{M}/{rep}/rec_{ch}.log').read())[1]) * 1e3; mult = {'triplet': 2., 'doublet': 1.}[rep]
    if ch in lo: check(okr(sg / (mult * lo[ch])), f'{rep} {ch} M={M}: sigma {sg:.4g} fb vs {mult:g} x sigma_LO = {mult * lo[ch]:.4g} fb ({sg / (mult * lo[ch]) - 1:+.1%})')
    else: print(f'SKIP sigma {ch}: no sigma_LO row for {rep} M={M}')
    fn = glob.glob(f'{base}/out_ufo/{rep}_{ch}_M{M}/L{L}_c*.root')
    if not fn: print(f'SKIP {ch}: no transport output at Lambda = {L}'); continue
    mac = open(fn[0].replace('.root', '.mac')).read()
    check(abs(float(re.search(r'decayCtau ([\d.]+) mm', mac)[1]) - ct) < 1e-3 and abs(float(re.search(r'decayDelta ([\d.]+) MeV', mac)[1]) - dm * 1e3) < 1e-3, f'{ch}: transport ctau = {ct} mm, dm = {dm * 1e3:.3f} MeV as in ms_params.txt')
    a = uproot.open(fn[0])['events'].arrays(['q_pdg', 'dec_side'], library='np')
    ids = collections.Counter(tuple(sorted(int(v) for v in p)) for p in a['q_pdg']); n = len(a['q_pdg'])
    check(sum(v for k, v in ids.items() if k in okset) / n > .99, f'{ch}: final-state ids {dict(ids)}')
    nd = np.array([len({int(s) for s in d}) for d in a['dec_side']]); check((nd == want).mean() > .98, f'{ch}: {want} decayed charged quirk(s) per event in {(nd == want).mean():.1%} of events')
if rep == 'doublet' and os.path.exists(f'{base}/M{M}/{rep}/rec_nn.log'):
    sg = float(re.search(r'sigma = ([\d.eE+-]+) pb', open(f'{base}/M{M}/{rep}/rec_nn.log').read())[1]) * 1e3
    if 'nn' in lo: check(okr(sg / lo['nn']), f'doublet nn M={M}: sigma {sg:.4g} fb vs sigma_LO = {lo["nn"]:.4g} fb ({sg / lo["nn"] - 1:+.1%})')
    ids = collections.Counter(tuple(sorted(int(l.split()[3]) for l in ev if abs(int(l.split()[3])) in (17, 18) and l.split()[-1] == '1')) for ev in
                              (e.splitlines() for e in open(f'{base}/M{M}/{rep}/rec_nn.hepmc3').read().split('\nE ')[1:]) for ev in [[x for x in ev if x.startswith('P ')]])
    check(set(ids) == {(-18, 18)}, f'nn: final-state ids {dict(ids)}')
sys.exit(1 if bad else 0)
