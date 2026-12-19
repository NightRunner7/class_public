"""ACT DR6 (+ Planck PR4) CMB lensing for linear accDM runs.

Differences from the plain act_dr6_lenslike MontePython wrapper:
- C_L^kk = C_L^kk,lin * [1 + alpha_nl (B_L - 1)], with B_L a fixed ΛCDM non-linear boost
  (make_nl_template.py). The cosmology must be computed linear; accDM's own non-linear response
  is not modelled (see README.md).
- Only bins whose highest L is <= lmax_cut are kept, for ACT and Planck alike, with the covariance
  block of those bins and the Hartlap factor for their number.
- Theory spectra are read up to lmax_theory (the CONNECT emulators stop at 2500; CONNECT's own
  spline extrapolation beyond that is off by Δχ² ~ 50) and continued to L = 2999 by fits (extend()).
  The continuation errs by Δχ² ≲ 0.3 against CLASS to 3000 (check_act_likelihood.py); set
  lmax_theory = 2999 for CLASS runs with l_max_scalars >= 3000, which makes it exact.
- The binned likelihood corrections are precomputed as (bins x 3000) matrices, so a call costs a
  few small matrix-vector products instead of 3000 x 3000 ones. check_act_likelihood.py compares
  the result with act_dr6_lenslike.generic_lnlike.
"""
import os

import numpy as np

import io_mp
from likelihood_class import Likelihood

CMB = ('tt', 'ee', 'bb', 'te')      # order of the first axis of dAL_dC
PP_FIT, CMB_FIT = 2300, 1500        # first L of the fits that continue the spectra above lmax_theory


class act_dr6_lenslike_accdm(Likelihood):

    def __init__(self, path, data, command_line):
        Likelihood.__init__(self, path, data, command_line)
        import act_dr6_lenslike as alike

        nl = str(data.cosmo_arguments.get('non linear', data.cosmo_arguments.get('non_linear', 'none')))
        if nl.lower() not in ('none', 'no', 'linear', ''):
            raise io_mp.LikelihoodError(
                "act_dr6_lenslike_accdm applies the LCDM non-linear boost itself; compute the "
                "cosmology linear (found 'non linear' = %s)" % nl)
        self.need_cosmo_arguments(data, {'lensing': 'yes', 'output': 'tCl lCl pCl'})

        boost = np.loadtxt(os.path.join(self.folder, self.nl_template))[:, self.nl_template_column]
        # The binned matrices are ~2 MB, the data they come from 2.7 GB: build them once per set-up
        ddir = os.path.join(self.data_directory, self.ddir)
        cache = os.path.join(ddir, 'accdm_cache_{}_lmax{}_lensonly{}_corr{}.npz'.format(
            self.variant, self.lmax_cut, int(self.lens_only), int(self.like_corrections)))
        if os.path.exists(cache):
            self.load(cache, boost)
        else:
            self.setup(alike.load_data(self.variant, ddir=ddir, lens_only=self.lens_only,
                                       like_corrections=self.like_corrections), boost)
            self.save(cache)

    def set_boost(self, boost, n):
        self.boost = np.ones(n)
        self.boost[:min(n, boost.size)] = boost[:n]

    def save(self, path):
        arrays = {'P': self.P, 'data_vec': self.data_vec, 'cinv': self.cinv}
        if self.corrections:
            arrays['K'] = self.K
            arrays.update({'M_' + s: m for s, m in self.M.items()})
            arrays.update({'fid_' + s: f for s, f in self.fid.items()})
        tmp = '{}.{}.tmp.npz'.format(path[:-4], os.getpid())        # atomic: chains start together
        np.savez(tmp, **arrays)
        os.replace(tmp, path)

    def load(self, path, boost):
        with np.load(path) as z:
            self.P, self.data_vec, self.cinv = z['P'], z['data_vec'], z['cinv']
            self.corrections = 'K' in z
            if self.corrections:
                self.K = z['K']
                self.M = {s: z['M_' + s] for s in CMB}
                self.fid = {s: z['fid_' + s] for s in CMB + ('kk',)}
        self.nbins = self.data_vec.size
        self.set_boost(boost, self.P.shape[1])

    def setup(self, d, boost):
        """Select bins, precompute the binned corrections; d is act_dr6_lenslike.load_data's output."""
        self.corrections = d['likelihood_corrections']
        blocks = [('', d['binmat_act'])] + ([('_planck', d['binmat_planck'])] if d['include_planck'] else [])
        n = blocks[0][1].shape[1]                                      # theory length, L = 0..n-1
        self.set_boost(boost, n)

        keep, P, K, M, offset = [], [], [], {s: [] for s in CMB}, 0
        for suff, binmat in blocks:
            sel = np.array([np.nonzero(row)[0].max() <= self.lmax_cut for row in binmat])
            keep.extend(offset + np.nonzero(sel)[0])
            offset += len(binmat)
            b = binmat[sel]
            P.append(b)
            if self.corrections:
                fal = d['fAL' + suff]
                w = d['fiducial_cl_kk'].copy()
                ls = np.arange(n)
                w[ls >= 2] /= fal[ls >= 2]
                K.append(b @ d['dN1_kk' + suff])
                for i, s in enumerate(CMB):
                    M[s].append(-2.*(b*w) @ d['dAL_dC' + suff][i] + b @ d['dN1_' + s + suff])
        keep = np.array(keep)
        self.P = np.vstack(P)
        if self.corrections:
            self.K = np.vstack(K)
            self.M = {s: np.vstack(M[s]) for s in CMB}
            self.fid = {s: d['fiducial_cl_' + s].copy() for s in CMB + ('kk',)}
        self.data_vec = d['data_binned_clkk'][keep]
        nsims = 400 if d['include_planck'] else 796                   # load_data's defaults
        self.cinv = np.linalg.inv(d['cov'][np.ix_(keep, keep)])*(nsims - keep.size - 2.)/(nsims - 1.)
        self.nbins = keep.size

    def extend(self, cl, t_cmb):
        """C_L^kk and the CMB C_l (muK^2) on L = 0..N-1 from the model's spectra up to lmax_theory.

        Above lmax_theory: C^pp continues as a straight line in log L - log C fitted on PP_FIT..lmax_theory
        (exact to Δχ² ≤ 0.003); TT and EE as the fiducial times exp(quadratic in l) fitted to the ratio on
        CMB_FIT..lmax_theory, the damping-tail shape; TE as the fiducial times sqrt(r_TT r_EE). A constant
        BB (CONNECT's placeholder) is replaced by the fiducial BB.
        """
        N = self.P.shape[1]
        n = min(self.lmax_theory, len(cl['pp']) - 1) + 1
        L = np.arange(N, dtype=float)
        pp = np.zeros(N)
        pp[:n] = cl['pp'][:n]
        if n < N:
            m = slice(PP_FIT, n)
            pp[n:] = np.exp(np.polyval(np.polyfit(np.log(L[m]), np.log(pp[m]), 1), np.log(L[n:])))
        kk = (L*(L + 1.))**2/4.*pp
        if not self.corrections:
            return kk, None
        cmb = {}
        for s in CMB:
            cmb[s] = self.fid[s].copy()
            cmb[s][:n] = cl[s][:n]*t_cmb**2
        if np.all(cl['bb'][2:n] == cl['bb'][2]):
            cmb['bb'] = self.fid['bb'].copy()
        if n < N:
            m, ratio = slice(CMB_FIT, n), {}
            for s in ('tt', 'ee'):
                fit = np.polyfit(L[m], np.log(cmb[s][m]/self.fid[s][m]), 2)
                ratio[s] = np.exp(np.polyval(fit, L[n:]))
                cmb[s][n:] = self.fid[s][n:]*ratio[s]
            cmb['te'][n:] = self.fid['te'][n:]*np.sqrt(ratio['tt']*ratio['ee'])
        return kk, cmb

    def theory(self, cl, t_cmb, alpha):
        """Binned C_L^kk (with corrections) from CLASS-style C_l (ell from 0, dimensionless)."""
        kk, cmb = self.extend(cl, t_cmb)
        kk *= 1. + alpha*(self.boost - 1.)
        out = self.P @ kk
        if self.corrections:
            out += self.K @ (kk - self.fid['kk'])
            for s in CMB:
                out += self.M[s] @ (cmb[s] - self.fid[s])
        return out

    def loglkl(self, cosmo, data):
        alpha = data.mcmc_parameters['alpha_nl']['current']*data.mcmc_parameters['alpha_nl']['scale']
        delta = self.data_vec - self.theory(cosmo.lensed_cl(self.lmax_theory), cosmo.T_cmb()*1e6, alpha)
        return -0.5*delta @ self.cinv @ delta
