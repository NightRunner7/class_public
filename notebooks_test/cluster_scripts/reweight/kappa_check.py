#!/usr/bin/env python
"""Points for the real-likelihood check of notebook 25: does kappa >= 4 change chi^2 at the limit?

    python kappa_check.py RUN_DIR       # writes RUN_DIR/points.txt for emulator_chi2_validation.py evaluate

Evaluated with the log.param of the 4-parameter CLASS scan (var_all/class/ft_m_k_at_m3_cut: Planck
2018 lite + lowl + lensing + DESI DR2, CLASS directly), so the columns are that file's varying parameters
in chain units. Per mass, at a_t = 0.133 and the LCDM best fit nb22 used (accdm_nb.CHAIN_SETTINGS_OCT07):

- f_tilde = 1e-6, kappa = 12.1: the reference (nb22's NULL);
- f_tilde = F4 (nb22's mock f4 at kappa 12.1) and LIM (the fixed-transition chains' 95% limit,
  project_monopoles/results/limits_k12.1a0.133.csv), each at kappa = 4, 12.1 and 19.95
  (log10 kappa <= 1.3 in that log.param; 20 itself lies outside it, so 10^1.2999).

numpy only, so it runs under kruk's /opt/anaconda3/bin/python too.
"""
import os
import sys

import numpy as np

COLUMNS = ['omega_b', 'omega_dm_tot', 'H0', 'ln10^{10}A_s', 'n_s', 'tau_reio', 'f_tilde',
           'log10m_acc_in_GeV', 'log10kappa_acc', 'log10a_t_acc', 'A_planck']
LCDM = {'omega_b': 2.246728, 'omega_dm_tot': 0.1176592, 'H0': 68.34158, 'ln10^{10}A_s': 3.052865,
        'n_s': 0.9694445, 'tau_reio': 0.06127875, 'A_planck': 1.00061}     # omega_b in chain units (x100)
A_T = 0.133
KAPPAS = [4.0, 12.1, 10 ** 1.2999]               # 19.95: just inside log10 kappa <= 1.3
F_NULL = 1e-6
F4 = {11: 0.00555, 12: 0.0216, 13: 0.0267, 14: 0.0360, 15: 0.0851, 16: 0.435}
LIM = {11: 10 ** -2.2277, 12: 10 ** -1.9122, 13: 10 ** -1.7827, 14: 10 ** -1.5866, 15: 10 ** -1.1457,
       16: 10 ** -0.4045}


def points():
    """(label, {column: value}) per point, in the order they are evaluated."""
    out = []
    for lm in sorted(F4):
        base = dict(LCDM, log10m_acc_in_GeV=float(lm), log10a_t_acc=np.log10(A_T))
        out.append(('m{} null'.format(lm), dict(base, f_tilde=F_NULL, log10kappa_acc=np.log10(12.1))))
        for tag, f in (('f4', F4[lm]), ('lim', LIM[lm])):
            for k in KAPPAS:
                out.append(('m{} {} k{:.4g}'.format(lm, tag, k),
                            dict(base, f_tilde=f, log10kappa_acc=np.log10(k))))
    return out


def main():
    run_dir = sys.argv[1]
    path = os.path.join(run_dir, 'points.txt')
    pts = points()
    rows = [[0.0] + [p[c] for c in COLUMNS] for _, p in pts]      # first column: chain chi2, unused
    np.savetxt(path, rows, fmt='%.10e', header='chi2_chain ' + ' '.join(COLUMNS))
    with open(os.path.join(run_dir, 'labels.txt'), 'w') as fh:
        fh.write('\n'.join('{} {}'.format(i, label) for i, (label, _) in enumerate(pts)) + '\n')
    print('{} points -> {}'.format(len(pts), path))


if __name__ == '__main__':
    main()
