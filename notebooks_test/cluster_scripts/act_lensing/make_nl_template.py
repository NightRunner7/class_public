#!/usr/bin/env python
"""ΛCDM non-linear boost of C_L^φφ, B_L = C_L^NL / C_L^lin, for the act_dr6_lenslike_accdm likelihood.

accDM runs are linear, and halofit/HMcode cannot be trusted for accDM (halofit counts the daughters in
its neutrino fraction; HMcode does not converge at m ≥ 1e15.3). The likelihood therefore multiplies the
model's linear C_L^φφ by this fixed ΛCDM boost, so only ΛCDM non-linear physics enters and accDM's own
non-linear response is a second-order error (see README.md).

Fiducial: Planck 2018 best fit, one 0.06 eV neutrino and N_ur = 2.0308 as in the chains. Columns:
L, B_L(HMcode), B_L(halofit), for L = 0..3000 (B = 1 below L = 2).

    python make_nl_template.py lcdm_nl_boost_template.txt
"""
import sys

import numpy as np
from classy import Class

LMAX = 3000
FIDUCIAL = {'omega_b': 0.022383, 'omega_cdm': 0.12011, 'H0': 67.32, 'A_s': 2.1005829616811546e-9,
            'n_s': 0.96605, 'tau_reio': 0.0543, 'N_ur': 2.0308, 'N_ncdm': 1, 'm_ncdm': 0.06,
            'output': 'tCl,pCl,lCl', 'lensing': 'yes', 'l_max_scalars': LMAX}


def clpp(non_linear):
    c = Class()
    c.set({**FIDUCIAL, **({'non linear': non_linear} if non_linear else {})})
    c.compute()
    pp = c.raw_cl(LMAX)['pp']
    c.struct_cleanup()
    return pp


def main(out):
    lin = clpp(None)
    boosts = []
    for nl in ('hmcode', 'halofit'):
        b = np.ones(LMAX + 1)
        b[2:] = clpp(nl)[2:]/lin[2:]
        boosts.append(b)
    L = np.arange(LMAX + 1)
    np.savetxt(out, np.column_stack([L] + boosts), fmt=['%d', '%.8f', '%.8f'],
               header='L  B_hmcode  B_halofit   (LCDM C_L^pp non-linear / linear; ' + ', '.join(
                   '{}={}'.format(k, v) for k, v in FIDUCIAL.items() if k not in ('output', 'lensing')) + ')')
    for l in (100, 200, 339, 400, 763):
        print('L = {:4d}: B_hmcode = {:.4f}, B_halofit = {:.4f}'.format(l, boosts[0][l], boosts[1][l]))


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'lcdm_nl_boost_template.txt')
