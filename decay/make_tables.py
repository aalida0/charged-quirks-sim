#!/usr/bin/env python3
"""Transport inputs of the two multiplets: finite-M mass splitting, exclusive decay table, c*tau (mm) per mass.
usage: make_tables.py <outdir>  ->  <outdir>/ms_params.txt and <outdir>/tab_<rep>_M<M>.txt (charge -1 names of the transport convention)"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # also works under python -I
from ctau import delta_m_M, channel_widths, hbar, c_cm

REPS = {'doublet': (.5, .5, 1.), 'triplet': (1., 0., 2.)}   # T, Y, kappa = W coupling^2 relative to the doublet
MASSES = (300, 500, 750, 1000, 1500, 2000)
LEP = {'e': ('e-', 'anti_nu_e'), 'mu': ('mu-', 'anti_nu_mu'), 'tau': ('tau-', 'anti_nu_tau')}
out = sys.argv[1]
with open(f'{out}/ms_params.txt', 'w') as par:
    for M in MASSES:
        for rep, (T, Y, kappa) in REPS.items():
            D = delta_m_M(T, Y, M)                                       # one-loop gauge splitting at finite M
            w = channel_widths(D, kappa, M0=M - D); tot = sum(w.values())  # e, mu, tau, pi, pi pi0 (valid below Delta m ~ 0.8 GeV)
            with open(f'{out}/tab_{rep}_M{M}.txt', 'w') as f:
                f.write(f'# charged quirk -> neutral quirk + X; Delta m = {D * 1e3:.1f} MeV, kappa = {kappa}, M0 = {M - D:g} GeV\n')
                f.write('# weight = partial width / GeV (exclusive channels, static-source V-A current)\n')
                for k, v in w.items():
                    if v > 0: f.write(f'{v:.6e}  ' + {'pi': 'pi-', 'pipi': 'pi-  pi0'}.get(k, '  '.join(LEP.get(k, ()))) + '\n')
            ct = float(f'{hbar / tot * c_cm * 10:.6g}')                  # mm
            par.write(f'M={M} {rep} dm={D!r} GeV ctau={ct:.4f} mm\n')
