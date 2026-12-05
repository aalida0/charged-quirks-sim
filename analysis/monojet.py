#!/usr/bin/env python3
"""Generator-level recast of the ATLAS monojet search (arXiv:2102.10874, 139/fb) for the quirk pair (quirks invisible), channels dy, w and, for the doublet, nn (Z-mediated Q0 Q0bar).
Selection: MET > cut; pT(j1) > 150 GeV, |eta| < 2.4; <= 4 jets with pT > 30, |eta| < 2.8; dphi(jet, MET) > 0.4 (0.6 for MET <= 250); lepton / photon veto trivially passed, trigger fully efficient.
No detector efficiency (eps = 1): sigma_fid is an upper bound on sigma x A x eps, R = sigma_fid / sigma_lim < 1 = not constrained even for eps = 1.
Recoil-enriched samples (pair pT > 180 GeV): valid for MET >= 250 GeV.  Limits: observed model-independent IM0-IM10 of the paper (fb).
usage: monojet.py <sample dir> <out.csv> [--M 300,500,750,1000,1500]"""
import sys, os, csv, argparse, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from common import *
ap = argparse.ArgumentParser(); ap.add_argument('base'); ap.add_argument('out'); ap.add_argument('--M', default='300,500,750,1000,1500'); ar = ap.parse_args()
KF = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', 'ufo_sigma_K.csv'); rng = np.random.default_rng(7)
LIM = {200: 736., 250: 296., 300: 150., 350: 86., 400: 52., 500: 21., 600: 10., 700: 4.1, 800: 2.1, 900: 1.2, 1000: 1.3}   # fb, observed
def passes(pt, eta, ph, met, mph, cut):
    if met < cut or len(pt) == 0 or pt[0] < 150. or abs(eta[0]) > 2.4 or len(pt) > 4: return False
    return all(dphi(mph, p) > (0.6 if met <= 250. else 0.4) for p in ph)
rows = []
for M in [int(m) for m in ar.M.split(',')]:
    for rep in ('doublet', 'triplet'):
        if not os.path.isdir(f'{ar.base}/M{M}/{rep}'): continue   # one multiplet per sample dir is fine
        tot = {c: 0. for c in LIM}; err = dict(tot); per = {}
        for ch in ('dy', 'w') + (('nn',) if rep == 'doublet' else ()):
            sg, n, jm = sample(ar.base, rep, M, ch); sc = sg / n * K(KF, rep, ch, M); acc = {c: 0 for c in LIM}
            for k in range(len(jm['evnum'])):
                o = objects(jm, k, rng, 30.)
                for c in LIM: acc[c] += passes(*o, c)
            for c in LIM: tot[c] += sc * acc[c]; err[c] += sc ** 2 * acc[c]; per[ch, c] = sc * acc[c]
        for c in LIM: rows.append(dict(M_GeV=M, rep=rep, MET_cut=c, sigma_fid_NLO_fb=tot[c], err_fb=err[c] ** .5, sigma_lim_fb=LIM[c], R=tot[c] / LIM[c], dy_fb=per['dy', c], w_fb=per['w', c], nn_fb=per.get(('nn', c), 0.)))
        print(f"M={M} {rep}: " + ' '.join(f'{c}:{tot[c]:.3g}({tot[c]/LIM[c]:.2g})' for c in LIM), flush=True)
with open(ar.out, 'w', newline='') as fh: wr = csv.DictWriter(fh, fieldnames=list(rows[0])); wr.writeheader(); wr.writerows(rows)
