"""Shared pieces of the recasts: ATLAS efficiency maps, generator-level jet/MET smearing, sample / K-factor / lifetime readers."""
import re, csv, numpy as np
SOFT = 8.0                                     # GeV per MET component: unclustered / soft term
def jet_sigma(pt): return np.sqrt(0.5 ** 2 / np.maximum(pt, 1.) + 0.03 ** 2)   # relative jet pT resolution
def dphi(a, b): return abs((a - b + np.pi) % (2 * np.pi) - np.pi)

def maps(atl):
    """ATLAS-SUSY-2018-19 HEPData maps: MET trigger eff(MET, pT jet1), tracklet eff(eta, R_decay) -> (values, x edges, y edges) each"""
    import uproot
    f = uproot.open(f'{atl}/DisappearingTrack2018-EfficiencyMaps.root')
    h = lambda n: (np.nan_to_num(f[n].values()), f[n].axes[0].edges(), f[n].axes[1].edges())
    return h('eff_trigger_average'), h('h_effmap_average_EWK')
def look(m, x, y):
    v, ex, ey = m; i = np.searchsorted(ex, x, side='right') - 1; j = np.searchsorted(ey, y, side='right') - 1
    return 0. if min(i, j) < 0 or i >= v.shape[0] or j >= v.shape[1] else float(v[i, j])

def objects(jm, k, rng, ptmin):
    """smeared jets (pT > ptmin, |eta| < 2.8, pT-ordered) and MET of event k of a jetmet.py file; the MET follows the jet smearing"""
    jets = jm['jets'][k]; jets = jets[jets[:, 0] > 0]; pt, eta, ph = jets[:, 0].copy(), jets[:, 1], jets[:, 2]
    mx, my = jm['metx'][k], jm['mety'][k]; fct = 1. + rng.normal(0., jet_sigma(pt)); dpt = pt * (fct - 1.)
    mx -= np.sum(dpt * np.cos(ph)); my -= np.sum(dpt * np.sin(ph)); mx += rng.normal(0., SOFT); my += rng.normal(0., SOFT)
    pt = pt * fct; sel = (np.abs(eta) < 2.8) & (pt > ptmin); o = np.argsort(-pt[sel])
    return pt[sel][o], eta[sel][o], ph[sel][o], float(np.hypot(mx, my)), float(np.arctan2(my, mx))
def presel(trig, pt, eta, ph, met, mph):
    """ATLAS DT pre-selection -> (trigger efficiency, kinematics pass): MET > 200, pT(j1) > 100, min dphi(jet pT > 50, MET) > 1"""
    if len(pt) == 0 or np.any(np.abs(eta) > 2.4): return 0., False
    t = 1. if met > 500. else look(trig, met, min(499., pt[0]))
    d = [dphi(mph, ph[i]) for i in range(min(4, len(pt))) if pt[i] >= 50.]
    return t, met >= 200. and pt[0] >= 100. and (min(d) if d else 99999.) > 1.

def K(kfile, rep, ch, M):
    """K = sigma_NLO-QCD / sigma_LO of a channel, log-linear in M"""
    pts = sorted((float(r['M_GeV']), float(r['K'])) for r in csv.DictReader(open(kfile)) if r['rep'] == rep and r['ch'] == ch)
    assert pts, f'no K for {rep} {ch} in {kfile}'
    return float(np.interp(np.log(M), np.log([m for m, _ in pts]), [k for _, k in pts]))
def xs_nlo(kfile, rep, ch, M):
    """sigma_NLO-QCD (fb) of the channel, log-linear in M; triplet x2 (the table is one Dirac state). Normalises the samples: the generated sigma depends on the PDF set, the table does not"""
    pts = sorted((float(r['M_GeV']), float(r['sigma_NLO_fb'])) for r in csv.DictReader(open(kfile)) if r['rep'] == rep and r['ch'] == ch)
    assert pts, f'no sigma_NLO for {rep} {ch} in {kfile}'
    return {'triplet': 2., 'doublet': 1.}[rep] * float(np.exp(np.interp(np.log(M), np.log([m for m, _ in pts]), np.log([s for _, s in pts]))))
def params(data):
    """(M, rep) -> (dm GeV, ctau mm) from data/ms_params.txt"""
    p = {}
    for l in open(f'{data}/ms_params.txt'):
        m = re.match(r'M=(\d+) (\w+) dm=([\d.eE+-]+) GeV ctau=([\d.]+) mm', l); p[(int(m[1]), m[2])] = (float(m[3]), float(m[4]))
    return p
def sample(base, rep, M, ch):
    """(sigma fb, N events before the recoil filter, jets/MET file) of a prepared sample"""
    t = open(f'{base}/M{M}/{rep}/rec_{ch}.log').read()
    return float(re.search(r'sigma = ([\d.eE+-]+) pb', t)[1]) * 1e3, int(re.search(r'wrote (\d+) events', t)[1]), np.load(f'{base}/M{M}/{rep}/jm3_{ch}.npz')
