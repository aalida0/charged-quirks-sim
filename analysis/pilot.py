#!/usr/bin/env python3
"""Joint-acceptance pilot: pre-selection (trigger x kinematics, as dt_recast.py) x hit multiplicity of the decayed charged quirk x measurable non-helicity.
Hits = Geant4 sensitive-volume visits of the ATLAS-like card (pixel PXB 10 um, SCT 17 um), first hit of each distinct layer, smeared; no pattern recognition, no fakes.
A decayed charged quirk with >= 4 distinct layers gets a weighted circle fit; flags: chi2/ndf > 3 (C3), > 9 (C9) and R < 0.5 m (R5, strong curvature, not a non-helicity criterion).
3 layers fix a circle and cannot be tested (L3 = >= 3 layers). Compare with a string-free run (Lambda = 1 eV) to read the false-positive rate of the chi2 flag.
usage: pilot.py <sample dir> <rep> <ATLAS_data dir> <out.csv> [--M 300,500] [--L 30,100,300,1000]"""
import sys, os, glob, csv, argparse, numpy as np, uproot
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from common import *
ap = argparse.ArgumentParser(); ap.add_argument('base'); ap.add_argument('rep'); ap.add_argument('atl'); ap.add_argument('out')
ap.add_argument('--M', default='300,500,750,1000,1500'); ap.add_argument('--L', default='30,100,300,1000')
ar = ap.parse_args(); DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data')
TRIG, _ = maps(ar.atl); PAR = params(DATA); rng = np.random.default_rng(2024); rng2 = np.random.default_rng(77)   # rng2: hit smearing
TRK, PIX, SIG_PIX, SIG_STRIP = [2, 4], {2}, 0.010, 0.017      # mm

def cfit(x, y, s):
    """weighted circle fit (algebraic start, 5 Gauss-Newton steps on the geometric residual) -> (chi2/ndf, |R| mm)"""
    w = 1. / s ** 2; A = np.c_[2 * x, 2 * y, np.ones_like(x)]; b = x ** 2 + y ** 2
    c, *_ = np.linalg.lstsq(A * np.sqrt(w)[:, None], b * np.sqrt(w), rcond=None); xc, yc = c[0], c[1]; R = np.sqrt(max(c[2] + xc ** 2 + yc ** 2, 1e-12))
    for _ in range(5):
        dx, dy = x - xc, y - yc; rr = np.hypot(dx, dy) + 1e-12; J = np.c_[-dx / rr, -dy / rr, -np.ones_like(x)] / s[:, None]
        st, *_ = np.linalg.lstsq(J, -(rr - R) / s, rcond=None); xc, yc, R = xc + st[0], yc + st[1], R + st[2]
    return float(np.sum(((np.hypot(x - xc, y - yc) - R) / s) ** 2)) / (len(x) - 3), abs(R)
def layers(a, i, s):
    """first hit of each distinct tracker layer of quirk s, time ordered, smeared: x, y, sigma (None if no hit)"""
    sel = np.where((a['h_q'][i] == s) & np.isin(a['h_det'][i], TRK))[0]
    if len(sel) == 0: return None
    seen, keep = set(), []
    for k in sel[np.argsort(a['h_t0'][i][sel])]:
        key = (int(a['h_det'][i][k]), int(a['h_layer'][i][k]))
        if key not in seen: seen.add(key); keep.append(k)
    x = ((a['h_x0'][i] + a['h_x1'][i]) / 2)[keep]; y = ((a['h_y0'][i] + a['h_y1'][i]) / 2)[keep]; sg = np.where(np.isin(a['h_det'][i][keep], list(PIX)), SIG_PIX, SIG_STRIP)
    return x + rng2.normal(0, sg), y + rng2.normal(0, sg), sg

BR = ['genEvt', 'q_pdg', 'dec_side', 'h_q', 'h_det', 'h_layer', 'h_x0', 'h_y0', 'h_x1', 'h_y1', 'h_t0']; KF = f'{DATA}/ufo_sigma_K.csv'
keys = ('presel', 'L3', 'L4', 'C3', 'C9', 'R5'); rows = []
for M in [int(m) for m in ar.M.split(',')]:
    smp = {c: sample(ar.base, ar.rep, M, c) for c in ('dy', 'w')}
    for L in [int(v) for v in ar.L.split(',')]:
        S = dict.fromkeys(keys, 0.); E2 = dict.fromkeys(keys, 0.); N = dict.fromkeys(keys, 0); nep = 0
        for c, (sg, n, jm) in smp.items():
            a = uproot.open(glob.glob(f'{ar.base}/out_ufo/{ar.rep}_{c}_M{M}/L{L}_c*.root')[0])['events'].arrays(BR, library='np')
            idx = {int(e): k for k, e in enumerate(jm['evnum'])}; sc = sg / n * K(KF, ar.rep, c, M)
            for i, g in enumerate(a['genEvt'].astype(int)):
                trig, kin = presel(TRIG, *objects(jm, idx[g], rng, 20.))
                if trig <= 0. or not kin: continue
                fl = dict.fromkeys(keys, False); fl['presel'] = True
                for s in {int(v) for v in a['dec_side'][i]}:
                    ly = layers(a, i, s) if abs(int(a['q_pdg'][i][s])) == 17 else None
                    if ly is None or len(ly[0]) < 3: continue
                    fl['L3'] = True
                    if len(ly[0]) >= 4:
                        fl['L4'] = True; nep += 1; c2, R = cfit(*ly); fl['C3'] |= c2 > 3.; fl['C9'] |= c2 > 9.; fl['R5'] |= R < 500.
                for k in keys:
                    if fl[k]: S[k] += sc * trig; E2[k] += (sc * trig) ** 2; N[k] += 1
        rows.append(dict(M_GeV=M, rep=ar.rep, Lambda_eV=L, ctau_mm=PAR[(M, ar.rep)][1], nEndpoints_L4=nep, **{f'sigma_{k}_fb': S[k] for k in keys}, **{f'err_{k}_fb': E2[k] ** .5 for k in keys}, **{f'N_{k}': N[k] for k in keys}))
        print(f"M={M} L={L}: presel {S['presel']:.4g} fb | >=3 layers {S['L3']:.3g} | >=4 layers {S['L4']:.3g} (N={N['L4']}) | chi2>3 {S['C3']:.3g} (N={N['C3']}) | chi2>9 {S['C9']:.3g} | R<0.5m {S['R5']:.3g}", flush=True)
with open(ar.out, 'w', newline='') as fh: wr = csv.DictWriter(fh, fieldnames=list(rows[0])); wr.writeheader(); wr.writerows(rows)
