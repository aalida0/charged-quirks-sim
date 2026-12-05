#!/usr/bin/env python3
"""Map-based recast of the ATLAS disappearing-track search (ATLAS-SUSY-2018-19, arXiv:2201.02472, EWK region, sigma_vis < 0.037 fb) for decaying charged quirks.
Selection and maps as in the public recast of Ramos and Lessa (llprecasting/recastingCodes): MET trigger map, MET > 200, pT(j1) > 100, dphi > 1, tracklet map eff(eta, R_decay),
smeared (pT-binned, as the paper) tracklet pT > 60 GeV, 0.1 < |eta| < 1.9, dR(track, jet) > 0.4, event eff = trigger x (1 - prod(1 - eff_i)) over the decayed charged quirks (R_decay, eta, pT from Geant4).
String effect: the bending angle accumulated inside r < 125 mm minus the magnetic expectation (3.8 T) is turned into a q/pT shift at the ATLAS field (2 T) added to the tracklet
smearing; 'ideal' = same without it (wino-like). Jets/MET: generator level + parametrised smearing (no Delphes). Normalisation: sigma/N of the sample log x K.
usage: dt_recast.py <sample dir> <rep> <ATLAS_data dir> <out.csv> [--M 300,500] [--L 30,100,300,1000]  (sample dir: prep/ output + out_ufo/ of transport/run.sh)"""
import sys, os, glob, csv, argparse, numpy as np, uproot
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from common import *
ap = argparse.ArgumentParser(); ap.add_argument('base'); ap.add_argument('rep'); ap.add_argument('atl'); ap.add_argument('out')
ap.add_argument('--M', default='300,500,750,1000,1500'); ap.add_argument('--L', default='30,100,300,1000')
ar = ap.parse_args(); DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data')
TRIG, TRK = maps(ar.atl); PAR = params(DATA); rng = np.random.default_rng(2024)
TRKDET, BSIM, BATL, ESC = [2, 4], 3.8, 2.0, {1, 2}      # ATLAS-like card: PXB = 2, SCT = 4 (hit detectors); sim / ATLAS field (T); transport 'escaped' reasons
# q/pT smearing: crystal-ball-like core + exponential tails, (pT lower edge GeV, alpha, sigma in 1/TeV) per pT bin of the ATLAS paper (Table 4).
# The public recast code returns the first matching bin (20.94/TeV) for every pT; with it the wino limit comes out ~50 GeV below the official contour, the binned values reproduce it.
PAIRS = [(10., 1.86, 20.94), (15., 1.86, 19.54), (20., 1.86, 18.33), (25., 1.86, 17.01), (35., 1.82, 15.42), (45., 1.66, 14.49), (60., 1.54, 13.90), (100., 1.64, 14.03)]
def make_sampler(alpha, sigma):
    x = np.linspace(-800., 800., 32001); z = x / sigma
    cdf = np.cumsum(np.where(z < -alpha, np.exp(alpha * (z + alpha / 2)), np.where(z > alpha, np.exp(-alpha * (z - alpha / 2)), np.exp(-z ** 2 / 2)))); cdf /= cdf[-1]
    return lambda u: np.interp(u, cdf, x)
SAMP = [(p, make_sampler(al, sg)) for p, al, sg in PAIRS]
def smear(pt):   # sampler of the highest pT bin below the track pT (pT >= 10 GeV)
    return [fn for p, fn in SAMP if pt > p][-1]

def quirks(a, i, Lm=125.):
    """decayed charged quirks of event i: pT, pT0 at production, eta, phi, R of the decay, string bending dphis over the path L inside r < Lm"""
    res = []
    for j, s in enumerate(a['dec_side'][i]):
        s = int(s); pdg = int(a['q_pdg'][i][s])
        if abs(pdg) != 17: continue
        ppx, ppy, ppz = a['dec_ppx'][i][j] / 1e3, a['dec_ppy'][i][j] / 1e3, a['dec_ppz'][i][j] / 1e3
        pt = np.hypot(ppx, ppy); sq = 1. if pdg > 0 else -1.; dphis = 0.; L = 0.1
        sel = (a['h_q'][i] == s) & np.isin(a['h_det'][i], TRKDET)
        if sel.sum() >= 2:
            o = np.argsort(a['h_t0'][i][sel]); x = ((a['h_x0'][i] + a['h_x1'][i]) / 2)[sel][o]; y = ((a['h_y0'][i] + a['h_y1'][i]) / 2)[sel][o]
            r = np.hypot(x - a['q_x0'][i][s], y - a['q_y0'][i][s]); m = np.where(r < Lm)[0]
            if len(m) >= 2:                                           # last hit inside Lm: direction there vs production direction
                jj = m[-1]; px = a['h_px'][i][sel][o][jj]; py = a['h_py'][i][sel][o][jj]
                p0x, p0y = a['q_px0'][i][s], a['q_py0'][i][s]; L = r[jj] / 1e3
                d = (np.arctan2(py, px) - np.arctan2(p0y, p0x) + np.pi) % (2 * np.pi) - np.pi
                dphis = d - sq * 0.29979 * BSIM * L / (np.hypot(p0x, p0y) / 1e3)
        res.append(dict(pt=pt, pt0=np.hypot(a['q_px0'][i][s], a['q_py0'][i][s]) / 1e3, eta=np.arcsinh(ppz / max(pt, 1e-9)), phi=np.arctan2(ppy, ppx),
                        R=np.hypot(a['dec_x'][i][j], a['dec_y'][i][j]), dphis=dphis, L=L, sq=sq))
    return res
def track_eff(q, jeta, jphi, string):
    eff = look(TRK, q['eta'], q['R'])
    if eff <= 0. or q['pt0'] < 10.: return 0.
    qpt = q['sq'] * 1e3 / q['pt0'] + (1e3 * q['dphis'] / (0.29979 * BATL * q['L']) if string else 0.)
    ptm = 1e3 / abs(qpt + smear(q['pt0'])(q['u']))
    if ptm <= 60. or not 0.1 < abs(q['eta']) < 1.9: return 0.
    return 0. if any(np.hypot(q['eta'] - e, dphi(q['phi'], p)) < 0.4 for e, p in zip(jeta, jphi)) else eff

BR = ['genEvt', 'q_pdg', 'q_reason', 'q_x0', 'q_y0', 'q_px0', 'q_py0', 'dec_side', 'dec_x', 'dec_y', 'dec_ppx', 'dec_ppy', 'dec_ppz', 'h_q', 'h_det', 'h_x0', 'h_y0', 'h_x1', 'h_y1', 'h_px', 'h_py', 'h_t0']
KF = f'{DATA}/ufo_sigma_K.csv'; rows = []
for M in [int(m) for m in ar.M.split(',')]:
    smp = {c: sample(ar.base, ar.rep, M, c) for c in ('dy', 'w')}
    for L in [int(v) for v in ar.L.split(',')]:
        keys = ('vis', 'ideal', 'presel', 'pair'); S = dict.fromkeys(keys, 0.); E2 = dict.fromkeys(keys, 0.)
        for c, (sg, n, jm) in smp.items():
            a = uproot.open(glob.glob(f'{ar.base}/out_ufo/{ar.rep}_{c}_M{M}/L{L}_c*.root')[0])['events'].arrays(BR, library='np')
            idx = {int(e): k for k, e in enumerate(jm['evnum'])}; sc = xs_nlo(KF, ar.rep, c, M) / n    # fb per generated event, normalised to sigma_NLO of the channel
            for i, g in enumerate(a['genEvt'].astype(int)):
                pt, eta, ph, met, mph = objects(jm, idx[g], rng, 20.); trig, kin = presel(TRIG, pt, eta, ph, met, mph)
                if trig <= 0. or not kin: continue
                rs = [int(v) for v in a['q_reason'][i]]; qs = quirks(a, i)       # pair: a decayed charged quirk and the neutral one escaped (reason 4 = decayed)
                for q in qs: q['u'] = rng.random()
                v = dict(presel=trig, pair=trig * float(len(a['dec_side'][i]) > 0 and all(r in ESC or r == 4 for r in rs) and any(r in ESC for r in rs)))
                for key, st in (('vis', True), ('ideal', False)): v[key] = trig * (1. - np.prod([1. - track_eff(q, eta, ph, st) for q in qs]))
                for key in keys: S[key] += sc * v[key]; E2[key] += (sc * v[key]) ** 2
        rows.append(dict(M_GeV=M, rep=ar.rep, Lambda_eV=L, ctau_mm=PAR[(M, ar.rep)][1], **{f'sigma_{k}_fb': S[k] for k in keys}, **{f'err_{k}_fb': E2[k] ** .5 for k in keys}))
        print(f"M={M} L={L}: sigma_vis {S['vis']:.4g} +- {E2['vis']**.5:.2g} fb (ideal helix {S['ideal']:.4g}), presel {S['presel']:.4g}, neutral pair + presel {S['pair']:.4g}", flush=True)
with open(ar.out, 'w', newline='') as fh: wr = csv.DictWriter(fh, fieldnames=list(rows[0])); wr.writeheader(); wr.writerows(rows)
