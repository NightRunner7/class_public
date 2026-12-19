#!/usr/bin/env python
"""Check act_dr6_lenslike_accdm against act_dr6_lenslike.generic_lnlike, outside MontePython.

1. Exact: all bins, theory to L = 2999 with BB. The precomputed corrections must reproduce
   generic_lnlike (fed the same boosted C_L^kk) to rounding.
2. Emulator-like input: spectra only to 2500 and no BB, as CONNECT gives them. Δχ² of the
   continuation above 2500 (extend()) against the exact likelihood, for ΛCDM, accDM at the
   Planck+BAO limits, and ~1σ shifts of H0 and n_s.
3. Baseline cut (lmax_cut 339): number of bins, cost of one call, χ² against alpha_nl.

    python check_act_likelihood.py ACT_DATA_DIR      (the v1.2 directory)
"""
import os
import sys
import time
import types

import numpy as np
from classy import Class

for name in ('io_mp', 'likelihood_class'):                            # MontePython stand-ins
    if name not in sys.modules:
        sys.modules[name] = types.ModuleType(name)
sys.modules['likelihood_class'].Likelihood = object
sys.modules['io_mp'].LikelihoodError = RuntimeError
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE))
import act_dr6_lenslike as alike                                       # noqa: E402
from act_dr6_lenslike_accdm import act_dr6_lenslike_accdm            # noqa: E402

# The chains' settings at the ΛCDM best fit of the 10^14 GeV chain (CHAIN_SETTINGS_OCT07), computed linear
POINT = {'omega_b': 0.02246728, 'omega_dm_tot': 0.1176592, 'H0': 68.34158, 'ln10^{10}A_s': 3.052865,
         'n_s': 0.9694445, 'tau_reio': 0.06127875, 'N_ncdm': 2, 'N_ur': 2.0308, 'm_ncdm': '0.06, 0.1',
         'deg_ncdm': '1, 1', 'T_ncdm': '0.71611, 1', 'ncdm_quadrature_strategy': '0, 5',
         'ncdm_fluid_approximation': 3, 'accdm_q_log_share': 0.25, 'kappa_acc': 12.1, 'a_t_acc': 0.133,
         'vary_Gamma_acc': 'yes', 'acc_de_sink': 'yes', 'gauge': 'synchronous',
         'reionization_z_start_max': 80, 'evolver': 0, 'm_acc_in_GeV': 1e14, 'f_tilde': 0.0,
         'output': 'tCl,pCl,lCl', 'lensing': 'yes', 'l_max_scalars': 3000}
# accDM at the Planck+BAO 95% f_tilde limits (results/limits_k12.1a0.133.csv), and ~1σ shifts
CASES = {'LCDM': {}, '1e11': {'m_acc_in_GeV': 1e11, 'f_tilde': 10**-2.2277},
         '1e15.3': {'m_acc_in_GeV': 10**15.301, 'f_tilde': 0.1088},
         '1e16.3': {'m_acc_in_GeV': 10**16.301, 'f_tilde': 0.7173},
         'H0+0.6': {'H0': 68.94}, 'n_s+0.004': {'n_s': 0.9734}}


def likelihood(d, boost, lmax_cut, lmax_theory):
    lik = act_dr6_lenslike_accdm.__new__(act_dr6_lenslike_accdm)
    lik.lmax_cut, lik.lmax_theory = lmax_cut, lmax_theory
    lik.setup(d, boost)
    return lik


def lnl(lik, cl, t, alpha=1.):
    delta = lik.data_vec - lik.theory(cl, t, alpha)
    return -0.5*delta @ lik.cinv @ delta


def spectra(**change):
    c = Class()
    c.set({**POINT, **change})
    c.compute()
    out = c.lensed_cl(2999), c.T_cmb()*1e6
    c.struct_cleanup()
    return out


def emulator_like(cl):
    """What CONNECT returns: spectra to 2500 and a constant BB placeholder."""
    out = {s: v[:2501].copy() for s, v in cl.items()}
    out['bb'][:] = 1e-15
    return out


def main(ddir):
    d = alike.load_data('actplanck_baseline', ddir=ddir, lens_only=False, like_corrections=True)
    boost = np.loadtxt(os.path.join(HERE, 'act_dr6_lenslike_accdm', 'lcdm_nl_boost_template.txt'))[:, 1]
    cls = {name: spectra(**change) for name, change in CASES.items()}

    cl, t = cls['1e15.3']
    ell = cl['ell']
    exact = {c: likelihood(d, boost, c, 2999) for c in (339, 763)}
    kk = (ell*(ell + 1.))**2/4.*cl['pp']*boost[:ell.size]
    ref = alike.generic_lnlike(d, ell, kk, ell, *(cl[s]*t**2 for s in ('tt', 'ee', 'te', 'bb')))
    mine = lnl(exact[763], cl, t)
    print('1. all {} bins, L <= 2999 with BB (1e15.3): lnL = {:.10f}, generic_lnlike = {:.10f}, diff = {:.1e}'
          .format(exact[763].nbins, mine, ref, mine - ref))

    emu = {c: likelihood(d, boost, c, 2500) for c in (339, 763)}
    print('2. Δχ² of emulator-like input (to 2500, no BB) against exact; columns lmax_cut 339 | 763')
    for name, (cl, t) in cls.items():
        print('   {:10s} '.format(name) + ' | '.join('{:+.3f}'.format(
            -2*(lnl(emu[c], emulator_like(cl), t) - lnl(exact[c], cl, t))) for c in (339, 763)))

    base = emu[339]
    cl, t = emulator_like(cls['1e15.3'][0]), cls['1e15.3'][1]
    t0 = time.perf_counter()
    for _ in range(200):
        lnl(base, cl, t)
    print('3. lmax_cut 339: {} bins (of {}), {:.2f} ms per call'.format(
        base.nbins, emu[763].nbins, (time.perf_counter() - t0)/200*1e3))
    for a in (0., 1., 2.):
        print('   alpha_nl = {}: chi2 (1e15.3) = {:.3f} (L <= 339), {:.3f} (all bins)'.format(
            a, -2*lnl(base, cl, t, a), -2*lnl(emu[763], cl, t, a)))


if __name__ == '__main__':
    main(sys.argv[1])
