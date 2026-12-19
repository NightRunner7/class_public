#!/usr/bin/env python
"""Finish a PROSPECT f_tilde profile in CLASS: minimise chi^2 with CLASS at each profile point,
starting from the emulator best fit, so the quoted profile carries no emulator error.

  minimise RUN INDEX [--perturb S --seed N] [--maxfev N] [--subset all|cosmo|planck]
        one profile point (row INDEX of validation/points.txt, written by validate.py prepare);
        f_tilde fixed, the other varied parameters free. Writes polish/point_<INDEX>[_s<seed>].txt
        (result) and .log (every evaluation). --subset cosmo frees only the cosmological parameters
        and A_planck, with the other nuisances (e.g. the ~50 of eftdes) held at the PROSPECT best
        fit, and writes to polish_cosmo/ instead. --subset planck frees the cosmological parameters and
        every nuisance except eftdes's (polish_planck/).
  compare RUN [--dir polish|polish_cosmo]
        <dir>/profile_polished.txt and <dir>/compare.txt (limits from CLASS at the emulator best
        fits vs CLASS-minimised), then validate.compare(polished=True): <dir>/limits.txt and
        <dir>/profile_class.txt in validation/'s format. validate.py summary/collect prefer polish/.

The search runs in whitened coordinates z (x = x0 + L z, L L^T = the covariance of the free
parameters at fixed f_tilde, from the chain covmat), with scipy's COBYQA: derivative-free and
quadratic-model based, so it tolerates CLASS's ~0.01 chi^2 noise and needs O(100) calls in 7-D.
--perturb S starts from x0 + L * S * N(0,1) instead (convergence check from a different start).
Run from the MontePython root (default.conf), in the accDM env.
"""
import argparse
import glob
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import validate  # noqa: E402

PENALTY = 1e4      # chi^2 added outside the prior box (the box is far from the profile best fits)


def read_points(run):
    path = validate.points_path(os.path.join(run, 'validation'))
    with open(path) as handle:
        names = handle.readline().lstrip('#').split()[1:]
    return path, names, np.atleast_2d(np.loadtxt(path))


def chain_covmat(run, names):
    """Covariance of `names` in MontePython's 'current' units (the chain covmat is in physical units)."""
    yaml = glob.glob(os.path.join(run, 'm*.yaml'))[0]
    covmats, target = [], None
    for line in open(yaml):
        if line.strip().startswith(('start_from_mcmc:', 'start_from_covmat:')):
            target = line.split(':', 1)[1].strip().strip('"\'')
            folder = target if os.path.isdir(target) else os.path.dirname(target)
            covmats = [target] if target.endswith('.covmat') else glob.glob(os.path.join(folder, '*.covmat'))
    if not covmats and target:
        # no .covmat next to the chains: weighted sample covariance of the chain files (burn-in 30%);
        # their columns are weight, -lnL, then the varied parameters in the param file's order
        chains = sorted(glob.glob(target + '*.txt') if not os.path.isdir(target)
                        else glob.glob(os.path.join(target, '*.txt')))
        blocks = []
        for path in chains:
            try:
                t = np.atleast_2d(np.loadtxt(path))
            except ValueError:
                continue
            if t.shape[0] > 10 and t.shape[1] >= 2 + len(names):
                blocks.append(t[int(0.3 * len(t)):, :2 + len(names)])
        if blocks:
            t = np.vstack(blocks)
            return '{} chains {}*'.format(len(blocks), target), np.cov(t[:, 2:].T, aweights=t[:, 0])
    if not covmats:
        raise SystemExit('{}: no covmat found via the yaml'.format(run))
    with open(covmats[0]) as handle:
        header = [h.strip() for h in handle.readline().lstrip('#').split(',') if h.strip()]
    matrix = np.loadtxt(covmats[0])
    index = [header.index(n) for n in names]
    return covmats[0], matrix[np.ix_(index, index)]


def minimise(args):
    from scipy.optimize import minimize
    run = os.path.abspath(args.run)
    points_file, names, points = read_points(run)
    row = points[args.index]
    x_all = row[1:].copy()
    i_f = names.index('f_tilde')

    out_dir = os.path.join(run, 'polish' if args.subset == 'all' else 'polish_' + args.subset)
    if args.log10m is not None:          # another mass, started from this run's profile points
        out_dir += '_m{:g}'.format(args.log10m)
    os.makedirs(out_dir, exist_ok=True)
    tag = 'point_{:02d}'.format(args.index) + ('_s{}'.format(args.seed) if args.perturb else '')
    log = open(os.path.join(out_dir, tag + '.log'), 'w')

    from montepython.initialise import initialise
    import montepython.sampler as sampler
    work = os.path.join(out_dir, '_mp_' + tag)
    cosmo, data, _, _ = initialise('run -p {} -o {} -N 1'.format(os.path.join(run, 'validation', 'class.param'), work))
    if 'connect' in data.path.get('cosmo', '').lower():
        raise SystemExit('class.param points to the emulator, not CLASS')
    # eftdes (pyfowl) adds 'non linear': 'halofit' but reads only pk_lin; the emulators are
    # linear, so halofit here would shift the Planck chi^2 by setup (~2-3), not by emulator error
    if 'eftdes' in data.lkl and data.cosmo_arguments.pop('non linear', None) is not None:
        print("dropped 'non linear' (added by eftdes)", flush=True)
    if args.subset == 'cosmo':
        free = [i for i, n in enumerate(names)
                if i != i_f and (data.mcmc_parameters[n]['role'] == 'cosmo' or n == 'A_planck')]
    elif args.subset == 'planck':        # cosmology + every nuisance except eftdes's (held at the start)
        des = set(getattr(data.lkl['eftdes'], 'use_nuisance', [])) if 'eftdes' in data.lkl else set()
        free = [i for i, n in enumerate(names) if i != i_f and n not in des]
    else:
        free = [i for i in range(len(names)) if i != i_f]
    free_names = [names[i] for i in free]
    bounds = np.array([[data.mcmc_parameters[n]['initial'][k] for k in (1, 2)] for n in free_names], dtype=float)
    bounds = np.where(np.isnan(bounds), [-np.inf, np.inf], bounds)   # None in the param file: unbounded

    covmat_path, cov_phys = chain_covmat(run, names)
    cov = to_current_units(cov_phys, data, names)
    precision = np.linalg.inv(cov)
    cond = np.linalg.inv(precision[np.ix_(free, free)])  # covariance at fixed f_tilde (and fixed others)
    L = np.linalg.cholesky(cond)

    rng = np.random.default_rng(args.seed)
    z0 = args.perturb * rng.standard_normal(len(free)) if args.perturb else np.zeros(len(free))
    x0 = x_all[free].copy()
    likelihoods = sorted(data.lkl.keys())
    calls, xs = [], []

    def evaluate(x, breakdown=False):
        for name, value in zip(names, x_all):              # fixed ones at the PROSPECT best fit
            data.mcmc_parameters[name]['current'] = float(value)
        for name, value in zip(free_names, x):
            data.mcmc_parameters[name]['current'] = float(value)
        data.update_cosmo_arguments()
        if args.log10m is not None:
            data.cosmo_arguments['m_acc_in_GeV'] = 10 ** args.log10m
        data.need_cosmo_update = True
        try:
            loglike = sampler.compute_lkl(cosmo, data)
            chi2 = -2.0 * loglike if loglike > -1e29 else np.nan
            parts = [-2.0 * data.lkl[n].loglkl(cosmo, data) for n in likelihoods] if breakdown else []
        except Exception as error:
            print('# CLASS failure: {}: {}'.format(type(error).__name__, error), file=log, flush=True)
            chi2, parts = np.nan, [np.nan] * len(likelihoods) * breakdown
        try:
            cosmo.struct_cleanup()
        except Exception:
            pass
        return chi2, parts

    def objective(z):
        x = x0 + L @ z
        outside = np.sum(np.clip(bounds[:, 0] - x, 0, None) ** 2 + np.clip(x - bounds[:, 1], 0, None) ** 2)
        start = time.time()
        chi2, _ = evaluate(np.clip(x, bounds[:, 0], bounds[:, 1]))
        value = (chi2 if np.isfinite(chi2) else 1e5) + PENALTY * outside
        calls.append(value)
        xs.append(x)
        print('{:4d} {:.5f} {:6.1f}s  '.format(len(calls), value, time.time() - start)
              + ' '.join('{:.6g}'.format(v) for v in x), file=log, flush=True)
        return value

    print('# point {} of {}: f_tilde = {:.6g}, chain chi2 {:.5f}'.format(args.index, points_file, x_all[i_f], row[0]),
          file=log)
    print('# covmat {}; free {}'.format(covmat_path, free_names), file=log)
    print('# call chi2 time ' + ' '.join(free_names), file=log, flush=True)
    chi2_start = objective(np.zeros(len(free)))          # CLASS at the emulator best fit (call 1)
    result = minimize(objective, z0, method='COBYQA',
                      options=dict(initial_tr_radius=args.radius, final_tr_radius=args.final_radius,
                                   maxfev=args.maxfev))
    best = int(np.argmin(calls))                  # the lowest call (noise can make it differ from result.x)
    x_best = np.clip(xs[best], bounds[:, 0], bounds[:, 1])
    shift = np.linalg.norm(np.linalg.solve(L, x_best - x0))
    chi2_best, parts = evaluate(x_best, breakdown=True)
    header = ('f_tilde chi2_emulator_bestfit_class chi2_polished n_calls shift_sigma converged '
              + ' '.join(free_names) + ' ' + ' '.join('chi2__' + n for n in likelihoods))
    values = [x_all[i_f], chi2_start, chi2_best, len(calls), shift, float(result.success)] \
        + list(x_best) + list(parts)
    np.savetxt(os.path.join(out_dir, tag + '.txt'), np.atleast_2d(values), header=header, fmt='%.8g')
    print('# done: chi2 {:.4f} -> {:.4f} in {} calls, shift {:.2f} sigma, {}'.format(
        chi2_start, chi2_best, len(calls), shift, result.message), file=log, flush=True)


def to_current_units(cov, data, names):
    """MontePython covmats here are in physical units (omega_b ~ 0.022), the sampler works in the
    param file's units (omega_b ~ 2.2, scale 0.01). Per parameter, pick whichever reading puts the
    covmat sigma closer to the param file's proposal sigma."""
    factor = np.ones(len(names))
    for i, n in enumerate(names):
        s, sigma = data.mcmc_parameters[n]['scale'], data.mcmc_parameters[n]['initial'][3]
        if s != 1 and sigma > 0:
            raw = np.sqrt(cov[i, i])
            factor[i] = 1.0 / s if abs(np.log(raw / s / sigma)) < abs(np.log(raw / sigma)) else 1.0
    return cov * np.outer(factor, factor)


def compare(args):
    run = os.path.abspath(args.run)
    out_dir = os.path.join(run, args.dir)
    mass = os.path.basename(glob.glob(os.path.join(run, 'm*.param'))[0])[1:-len('.param')]
    main = sorted(p for p in glob.glob(os.path.join(out_dir, 'point_??.txt')))
    if not main:
        raise SystemExit('no {}/point_??.txt in {}'.format(args.dir, run))
    header = open(main[0]).readline().lstrip('#').split()
    table = np.vstack([np.atleast_2d(np.loadtxt(p)) for p in main])
    col = {h: i for i, h in enumerate(header)}
    f, start, best = table[:, col['f_tilde']], table[:, col['chi2_emulator_bestfit_class']], table[:, col['chi2_polished']]
    # restarts from perturbed starts: take the lower minimum and report the spread
    spread = np.zeros_like(f)
    for path in glob.glob(os.path.join(out_dir, 'point_??_s*.txt')):
        r = np.loadtxt(path)
        i = int(np.argmin(np.abs(f - r[col['f_tilde']])))
        spread[i] = max(spread[i], abs(r[col['chi2_polished']] - best[i]))
        best[i] = min(best[i], r[col['chi2_polished']])
    order = np.argsort(f)
    f, start, best, spread, table = f[order], start[order], best[order], spread[order], table[order]
    d_start, d_best = start - np.nanmin(start), best - np.nanmin(best)
    np.savetxt(os.path.join(out_dir, 'profile_polished.txt'),
               np.column_stack([f, d_start, d_best, start - best, table[:, col['n_calls']],
                                table[:, col['shift_sigma']], spread]),
               fmt='%.6f', header='f_tilde dchi2_class_at_emulator_bestfit dchi2_polished gain n_calls '
                                  'shift_sigma restart_spread')
    rows = []
    for label, d in (('class_at_emulator_bestfit', d_start), ('polished', d_best)):
        g = validate.gaussian_limits(f, d)
        rows.append([label, g['fc'], validate.crossing(f, d, 3.84), validate.crossing(f, d, 2.71), g['cls'],
                     g['expected'], g['sigma'], g['muhat'] / g['sigma'], g['resid']])
    with open(os.path.join(out_dir, 'compare.txt'), 'w') as handle:
        handle.write('# m = {}; profile = CLASS at the emulator best fits vs CLASS-minimised\n'.format(mass))
        handle.write('profile,f_tilde_95,f_tilde_95_wilks,f_tilde_95_onesided,f_tilde_95_cls,'
                     'f_tilde_95_expected,sigma,fhat_over_sigma,parabola_resid\n')
        for r in rows:
            handle.write(','.join([r[0]] + ['{:.6g}'.format(v) for v in r[1:]]) + '\n')
    print(open(os.path.join(out_dir, 'profile_polished.txt')).read())
    print(open(os.path.join(out_dir, 'compare.txt')).read())
    validate.compare(run, polished=True, polish_dir=args.dir)    # <dir>/limits.txt, as collect reads


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest='command', required=True)
    m = sub.add_parser('minimise')
    m.add_argument('run')
    m.add_argument('index', type=int)
    m.add_argument('--perturb', type=float, default=0.0, help='start offset, in sigma per whitened direction')
    m.add_argument('--seed', type=int, default=1)
    m.add_argument('--maxfev', type=int, default=300)
    m.add_argument('--radius', type=float, default=0.5, help='initial trust radius, in sigma')
    m.add_argument('--final-radius', type=float, default=0.03, help='final trust radius, in sigma')
    m.add_argument('--log10m', type=float, default=None,
                   help="evaluate at this accDM mass instead of the run's, starting from the run's points; "
                        'writes <dir>_m<mass>/')
    m.add_argument('--subset', choices=('all', 'cosmo', 'planck'), default='all',
                   help='free parameters: all but f_tilde, or cosmological + A_planck only')
    c = sub.add_parser('compare')
    c.add_argument('run')
    c.add_argument('--dir', default='polish', help='polish (all free) or polish_cosmo')
    args = parser.parse_args()
    minimise(args) if args.command == 'minimise' else compare(args)


if __name__ == '__main__':
    main()
