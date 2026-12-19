#!/usr/bin/env python
"""CLASS correction of a PROSPECT f_tilde profile made with a CONNECT emulator.

The emulator's chi^2 error drifts with f_tilde (at 1e15 GeV: -0.73 at f=0 to +0.08 at f=0.15),
which tilts the profile. The correction re-evaluates chi^2 with CLASS at the profile best fits
(not re-minimised: the error from that is second order in the parameter shift) and takes the
limits from the CLASS profile.

  prepare RUN   validation/points.txt  (PROSPECT best fits, columns in the param file's order)
                validation/class.param (the run's .param with CLASS instead of the CONNECT plugin)
  compare RUN   validation/profile_class.txt and validation/limits.txt, from the chi^2 results
                in validation/chi2_connect and validation/chi2_class (emulator_chi2_validation.py)
  compare-class-only RUN
                limits from a CLASS-only run (no emulator, no PROSPECT): RUN/polish_cosmo/point_NN.txt
                from polish_class.py --log10m, started from a neighbouring mass's profile points;
                described in RUN/CLASS_ONLY.txt. Writes polish_cosmo/profile_class.txt and limits.txt.
  compare-polished RUN
                the same in polish/, with the CLASS-minimised chi^2 of polish_class.py (CLASS
                minimum at each f_tilde, started from the PROSPECT best fit) in place of CLASS at
                the PROSPECT best fits. summary/collect use polish/limits.txt when it exists.
  summary [FAMILY]          one line per ~/Workplace/prospect/m*_<family> run (default planck_bao)
  collect [FAMILY [OUT]]    the same as a CSV (fixed_masses_linear.ipynb reads it)

limits.txt gives the boundary-corrected (Feldman-Cousins) 95% limit as f_tilde_95, plus Wilks
3.84 / one-sided 2.71 crossings, asymptotic CLs and the expected limit (see gaussian_limits).

validate.pbs runs prepare -> both evaluations -> compare. numpy only.
"""
import glob
import os
import re
import sys
import time

import numpy as np

# ~/Workplace on kruk; the Helios job scripts (*.sbatch) set ACCDM_ROOT=$WORK
ROOT = os.environ.get('ACCDM_ROOT') or os.path.expanduser('~/Workplace')
PROSPECT = os.path.join(ROOT, 'prospect')
CLASS_PATH = os.path.join(ROOT, 'class_accDM_refactor')
THRESHOLDS = (2.71, 3.84)
FINE_POINTS = 200001


def run_files(run):
    """The run's .param, its PROSPECT profile table and its validation folder."""
    params = [p for p in glob.glob(os.path.join(run, 'm*.param'))]
    if len(params) != 1:
        raise SystemExit('{}: expected one m*.param, found {}'.format(run, params))
    profiles = [p for p in glob.glob(os.path.join(run, 'output', '*', 'profile', 'f_tilde.txt'))
                if '/output/pilot/' not in p]
    if len(profiles) != 1:
        raise SystemExit('{}: expected one output/*/profile/f_tilde.txt, found {}'.format(run, profiles))
    return params[0], profiles[0], os.path.join(run, 'validation')


def points_path(validation):
    """validation/points.txt, or the points_m15.txt of the first (hand-made) run."""
    for name in ['points.txt'] + sorted(os.path.basename(p) for p in glob.glob(os.path.join(validation, 'points_*.txt'))):
        if os.path.exists(os.path.join(validation, name)):
            return os.path.join(validation, name)
    return os.path.join(validation, 'points.txt')


def read_profile(path):
    """PROSPECT's tab-separated profile table; rows of points without a finished optimisation are skipped."""
    with open(path) as handle:
        header = [h.strip() for h in handle.readline().split('\t')]
        rows = []
        for line in handle:
            try:
                rows.append([float(x) for x in line.split('\t')])
            except ValueError:
                print('  skip unfinished profile point: {}'.format(line.split('\t')[0].strip()))
    return header, np.array(rows)


def varying_names(param_text):
    """Varied parameters in the param file's order (what MontePython's data.get_mcmc_parameters returns)."""
    names = []
    for line in param_text.splitlines():
        match = re.match(r"data.parameters\['([^']+)'\]\s*=\s*\[(.*)\]", line)
        if match:
            fields = [x.strip() for x in match.group(2).split(',')]
            if float(fields[3]) != 0 and fields[5].strip(" '\"") in ('cosmo', 'nuisance'):
                names.append(match.group(1))
    return names


def prepare(run):
    param, profile, validation = run_files(run)
    os.makedirs(validation, exist_ok=True)
    param_text = open(param).read()

    lines = []
    for line in param_text.splitlines():
        if line.startswith(("data.cosmo_arguments['connect_model']", 'data.cosmo_arguments["connect_model"]')):
            continue
        if line.startswith("data.path['cosmo']"):
            line = "data.path['cosmo']\t= '{}'".format(CLASS_PATH)
        if line.startswith('data.cosmo_arguments.update('):
            line = re.sub(r",\s*'connect_model':\s*'[^']*'", '', line)
        lines.append(line)
    class_text = '\n'.join(lines) + '\n'
    if 'connect_model' in class_text:
        raise SystemExit('{}: could not remove connect_model from the CLASS param file'.format(param))
    with open(os.path.join(validation, 'class.param'), 'w') as handle:
        handle.write(class_text)

    header, rows = read_profile(profile)
    column = {name: i for i, name in enumerate(header)}
    names = varying_names(param_text)
    table = np.column_stack([2 * rows[:, column['-loglkl']]] + [rows[:, column[n]] for n in names])
    np.savetxt(os.path.join(validation, 'points.txt'), table,
               header='chi2_chain ' + ' '.join(names), fmt='%.10e')
    print('{}: {} points, varying {}'.format(run, len(table), names))


def load_results(folder):
    files = sorted(glob.glob(os.path.join(folder, 'chi2_chunk*.txt')))
    if not files:
        raise SystemExit('no chi2_chunk*.txt in {}'.format(folder))
    header = open(files[0]).readline().lstrip('#').split()
    table = np.vstack([np.atleast_2d(np.loadtxt(f)) for f in files])
    return header, table[np.argsort(table[:, 0])]


def crossing(f, delta_chi2, threshold):
    """First f above the profile minimum where the linearly interpolated Delta chi2 reaches
    ``threshold`` (a number, or an array over the fine grid)."""
    fine = np.linspace(f[0], f[-1], FINE_POINTS)
    interpolated = np.interp(fine, f, delta_chi2)
    start = np.argmin(interpolated)
    threshold = np.broadcast_to(threshold, fine.shape)
    above = np.nonzero(interpolated[start:] >= threshold[start:])[0]
    return fine[start + above[0]] if above.size else np.nan


# ---------------------------------------------------------------- boundary-corrected limits
#
# Herold, Ferreira & Heinrich 2024 (arXiv:2408.07700, Sec. III.6 and App. E): for a Gaussian
# parameter with a physical boundary mu >= 0, the profile LR measured from the best physical point,
#   t(mu) = (muhat - mu)^2 / sigma^2                if muhat >= 0,
#           mu^2 / sigma^2 - 2 mu muhat / sigma^2   if muhat < 0,
# is not chi^2(1) distributed, so the Delta chi^2 cutoff for a 95% (Feldman-Cousins) interval
# depends on mu/sigma: 2.71 near the boundary, rising to 3.84 beyond ~2 sigma. Their Table 3 is the
# same at 95.45% (2.86 -> 4.00); CUTOFF_95 below reproduces it at that level to 0.01. sigma and the
# (possibly unphysical) muhat come from a parabola fitted to the profile; no simulations.

def _norm_cdf(z):
    return 0.5 * _erfc(-np.asarray(z, dtype=float) / np.sqrt(2.0))


_erfc = np.vectorize(__import__('math').erfc)


def fc_cutoff_table(cl=0.95, mu_max=4.0, step=0.01):
    """Delta chi^2 cutoff of the boundary-corrected (Feldman-Cousins) construction against mu/sigma."""
    mus = np.arange(0.0, mu_max + step, step)
    cuts = []
    for mu in mus:
        x = np.linspace(mu - 10.0, mu + 10.0, 40001)
        weight = np.exp(-0.5 * (x - mu) ** 2)
        t = np.where(x >= 0, (x - mu) ** 2, mu ** 2 - 2.0 * mu * x)
        order = np.argsort(t)
        cumulative = np.cumsum(weight[order]) / weight.sum()
        cuts.append(t[order][np.searchsorted(cumulative, cl)])
    return mus, np.array(cuts)


CUTOFF_MU, CUTOFF_95 = fc_cutoff_table()


def fc_cutoff(mu_over_sigma):
    return np.interp(mu_over_sigma, CUTOFF_MU, CUTOFF_95, right=CUTOFF_95[-1])


def fc_upper_gaussian(muhat_over_sigma):
    """FC 95% upper limit, in units of sigma, for a Gaussian whose (possibly unphysical) best fit is
    muhat_over_sigma: where the profile of HFH Eq. (10) first reaches the cutoff above max(muhat, 0)."""
    x = muhat_over_sigma
    mu = np.linspace(0.0, max(x, 0.0) + 6.0, 60001)
    t = (x - mu) ** 2 if x >= 0 else mu ** 2 - 2.0 * mu * x
    above = (t >= fc_cutoff(mu)) & (mu > max(x, 0.0))
    return mu[np.argmax(above)]


# Expected-limit band: f_tilde = 0 true, so muhat/sigma ~ N(0, 1); the FC limit at these quantiles
# of muhat gives the median and the +-1, +-2 sigma band ("Brazil plot").
EXPECTED_QUANTILES = {'f_tilde_95_expected_lo2': -2.0, 'f_tilde_95_expected_lo1': -1.0,
                      'f_tilde_95_expected_hi1': 1.0, 'f_tilde_95_expected_hi2': 2.0}


def gaussian_limits(f, delta_chi2):
    """Boundary-aware limits from the profile and a parabola fitted to it.

    Returns sigma, muhat, the largest |fit - profile| (how Gaussian the profile looks), the
    Feldman-Cousins 95% upper limit (observed profile against the mu/sigma-dependent cutoff), the
    asymptotic CLs 95% upper limit (= flat-prior Bayesian for a Gaussian) and the median expected
    Feldman-Cousins limit if f_tilde = 0 were true."""
    a, b, c = np.polyfit(f, delta_chi2, 2)
    if a <= 0:
        return dict(sigma=np.nan, muhat=np.nan, resid=np.nan, fc=np.nan, cls=np.nan, expected=np.nan,
                    **{k: np.nan for k in EXPECTED_QUANTILES})
    sigma, muhat = 1.0 / np.sqrt(a), -b / (2.0 * a)
    resid = np.max(np.abs(np.polyval([a, b, c], f) - delta_chi2))
    fine = np.linspace(f[0], f[-1], FINE_POINTS)
    fc = crossing(f, delta_chi2, fc_cutoff(fine / sigma))
    # CLs(mu) = Phi((muhat - mu)/sigma) / Phi(muhat/sigma); solved on a grid reaching past the data
    mu = np.linspace(0.0, max(f[-1], muhat + 6.0 * sigma), FINE_POINTS)
    cls_curve = _norm_cdf((muhat - mu) / sigma) / _norm_cdf(muhat / sigma)
    cls = mu[np.argmax(cls_curve <= 0.05)] if np.any(cls_curve <= 0.05) else np.nan
    expected = sigma * fc_upper_gaussian(0.0)
    bands = {k: sigma * fc_upper_gaussian(q) for k, q in EXPECTED_QUANTILES.items()}
    return dict(sigma=sigma, muhat=muhat, resid=resid, fc=fc, cls=cls, expected=expected, **bands)


LIMIT_COLUMNS = ['mass', 'f_tilde_95', 'f_tilde_95_wilks', 'f_tilde_95_onesided', 'f_tilde_95_cls',
                 'f_tilde_95_expected', 'sigma', 'fhat_over_sigma', 'parabola_resid',
                 'f_tilde_95_emu', 'f_tilde_95_wilks_emu', 'emu_drift', 'max_emu_minus_prospect'] \
    + list(EXPECTED_QUANTILES) + ['class_profile']
PARABOLA_RESID_WARN = 0.3   # Delta chi^2; above this the Gaussian-based columns are unreliable

def polished_results(run, f, polish_dir='polish'):
    """CLASS-minimised chi^2 (and per-likelihood chi^2 at that minimum) at each f, from polish_class.py:
    polish/point_NN.txt, and the lower minimum where a restart polish/point_NN_s*.txt exists."""
    polish = os.path.join(run, polish_dir)
    files = sorted(glob.glob(os.path.join(polish, 'point_??.txt')) + glob.glob(os.path.join(polish, 'point_??_s*.txt')))
    if not files:
        raise SystemExit('{}: no polish/point_NN.txt (run polish.pbs first)'.format(run))
    header = open(files[0]).readline().lstrip('#').split()
    likelihoods = [h for h in header if h.startswith('chi2__')]
    out = np.full((len(f), 1 + len(likelihoods)), np.nan)
    for path in files:
        row = np.atleast_1d(np.loadtxt(path))
        i = int(np.argmin(np.abs(f - row[header.index('f_tilde')])))
        if abs(f[i] - row[header.index('f_tilde')]) > 1e-9 * max(1.0, abs(f[i])):
            raise SystemExit('{}: f_tilde {} matches no profile point'.format(path, row[header.index('f_tilde')]))
        chi2 = row[header.index('chi2_polished')]
        if np.isfinite(chi2) and not chi2 >= out[i, 0]:
            out[i] = [chi2] + [row[header.index(h)] for h in likelihoods]
    return likelihoods, out


def compare(run, polished=False, polish_dir='polish'):
    param, _profile, validation = run_files(run)
    mass = os.path.basename(param)[1:-len('.param')]
    points_file = points_path(validation)
    with open(points_file) as handle:
        names = handle.readline().lstrip('#').split()[1:]
    points = np.atleast_2d(np.loadtxt(points_file))
    f = points[:, 1 + names.index('f_tilde')]
    prospect_chi2 = points[:, 0]

    header_emu, emu = load_results(os.path.join(validation, 'chi2_connect'))
    header_class, cls = load_results(os.path.join(validation, 'chi2_class'))
    if polished:
        # same tables, CLASS columns replaced by the CLASS minimum at each f (per-likelihood split at
        # that minimum); outputs go to polish/ so the CLASS-at-best-fit validation stays as it was
        likelihoods_polished, values = polished_results(run, f, polish_dir)
        cls = np.column_stack([cls[:, 0], values[:, 0]] + [values[:, 1 + likelihoods_polished.index(h)]
                                                          if h in likelihoods_polished else np.full(len(f), np.nan)
                                                          for h in header_class[2:]])
        validation = os.path.join(run, polish_dir)
    if not (len(emu) == len(cls) == len(f)):
        raise SystemExit('{}: {} points, {} emulator and {} CLASS results'.format(run, len(f), len(emu), len(cls)))
    emu_chi2, class_chi2 = emu[:, 1], cls[:, 1]
    reproduce = np.nanmax(np.abs(emu_chi2 - prospect_chi2))
    failed = np.isnan(class_chi2)

    order = np.argsort(f)
    good = order[~failed[order]]
    d_emu = emu_chi2 - np.min(emu_chi2[good])
    d_class = class_chi2 - np.nanmin(class_chi2[good])

    likelihoods = [h for h in header_class if h.startswith('chi2__')]
    per_likelihood = np.column_stack([emu[:, header_emu.index(h)] - cls[:, header_class.index(h)]
                                      for h in likelihoods])
    table = np.column_stack([f, d_emu, d_class, emu_chi2 - class_chi2, per_likelihood])[order]
    np.savetxt(os.path.join(validation, 'profile_class.txt'), table, fmt='%.6f',
               header='f_tilde dchi2_emulator dchi2_class chi2_emu_minus_class '
                      + ' '.join('emu_minus_class__' + h[len('chi2__'):] for h in likelihoods))

    g_class = gaussian_limits(f[good], d_class[good])
    g_emu = gaussian_limits(f[good], d_emu[good])
    # no upward curvature but rising from f = 0: the sigma -> infinity limit of the Gaussian case,
    # where the FC cutoff is 2.71 everywhere, so FC = the 2.71 crossing (as for ~linear profiles)
    no_curvature_fc = []
    for g, d in ((g_class, d_class), (g_emu, d_emu)):
        if not np.isfinite(g['sigma']) and np.argmin(d[good]) == 0:
            g['fc'] = crossing(f[good], d[good], 2.71)
            no_curvature_fc.append(g is g_class)
    wilks = crossing(f[good], d_class[good], 3.84)
    upper = g_class['fc'] if np.isfinite(g_class['fc']) else wilks
    inside = good[f[good] <= (upper if np.isfinite(upper) else f.max())]
    drift = np.ptp((emu_chi2 - class_chi2)[inside]) if inside.size else np.nan
    values = [mass, g_class['fc'], wilks, crossing(f[good], d_class[good], 2.71), g_class['cls'],
              g_class['expected'], g_class['sigma'], g_class['muhat'] / g_class['sigma'],
              g_class['resid'], g_emu['fc'], crossing(f[good], d_emu[good], 3.84), drift, reproduce] \
        + [g_class[k] for k in EXPECTED_QUANTILES] + ['minimised' if polished else 'at_emulator_bestfit']

    warnings = []
    if reproduce > 0.01:
        warnings.append('emulator re-evaluation differs from PROSPECT by {:.3f}'.format(reproduce))
    if failed.any():
        warnings.append('CLASS failed at f = {}'.format(f[failed]))
    if np.argmin(d_class[good]) != 0:
        warnings.append('CLASS profile minimum at f = {:.4g}, not at 0'.format(f[good][np.argmin(d_class[good])]))
    if not np.isfinite(g_class['sigma']):
        warnings.append('profile has no upward curvature: no sigma/CLs/expected'
                        + ('; FC is the 2.71 crossing (linear limit)' if True in no_curvature_fc else ''))
    elif g_class['resid'] > PARABOLA_RESID_WARN:
        warnings.append('profile not parabolic (max residual {:.2f}): FC/CLs/expected unreliable'.format(g_class['resid']))
    elif g_class['sigma'] > f.max():
        warnings.append('profile ~linear over the grid (sigma = {:.2g} > grid {:.2g}): sigma, fhat_over_sigma and '
                        'the expected band are extrapolations; FC is the 2.71 crossing'.format(g_class['sigma'], f.max()))
    if not np.isfinite(g_class['fc']) and not np.isfinite(wilks):
        warnings.append('grid does not reach the cutoff: no limit below f = {:.3g}'.format(f.max()))

    with open(os.path.join(validation, 'limits.txt'), 'w') as handle:
        handle.write(','.join(LIMIT_COLUMNS) + '\n')
        handle.write(','.join(v if isinstance(v, str) else '{:.6g}'.format(v) for v in values) + '\n')
        for warning in warnings:
            handle.write('# WARNING {}\n'.format(warning))
    print(open(os.path.join(validation, 'limits.txt')).read(), end='')


def compare_class_only(run, polish_dir='polish_cosmo'):
    """limits.txt for a run that has only a CLASS-minimised profile (no emulator columns)."""
    mass = os.path.basename(run)[1:].split('_')[0]
    folder = os.path.join(run, polish_dir)
    files = sorted(glob.glob(os.path.join(folder, 'point_??.txt')) + glob.glob(os.path.join(folder, 'point_??_s*.txt')))
    if not files:
        raise SystemExit('{}: no {}/point_NN.txt'.format(run, polish_dir))
    header = open(files[0]).readline().lstrip('#').split()
    likelihoods = [h for h in header if h.startswith('chi2__')]
    best = {}
    for path in files:
        row = np.atleast_1d(np.loadtxt(path))
        f_value, chi2 = row[header.index('f_tilde')], row[header.index('chi2_polished')]
        if np.isfinite(chi2) and (f_value not in best or chi2 < best[f_value][header.index('chi2_polished')]):
            best[f_value] = row
    f = np.array(sorted(best))
    table = np.array([best[x] for x in f])
    chi2 = table[:, header.index('chi2_polished')]
    d_class = chi2 - chi2.min()
    nan = np.full(len(f), np.nan)
    np.savetxt(os.path.join(folder, 'profile_class.txt'),
               np.column_stack([f, nan, d_class, nan] + [nan] * len(likelihoods)), fmt='%.6f',
               header='f_tilde dchi2_emulator dchi2_class chi2_emu_minus_class '
                      + ' '.join('emu_minus_class__' + h[len('chi2__'):] for h in likelihoods))
    g = gaussian_limits(f, d_class)
    wilks = crossing(f, d_class, 3.84)
    if not np.isfinite(g['sigma']) and np.argmin(d_class) == 0:
        g['fc'] = crossing(f, d_class, 2.71)
    values = [mass, g['fc'], wilks, crossing(f, d_class, 2.71), g['cls'], g['expected'], g['sigma'],
              g['muhat'] / g['sigma'], g['resid'], np.nan, np.nan, np.nan, np.nan] \
        + [g[k] for k in EXPECTED_QUANTILES] + ['class_only']
    note = open(os.path.join(run, 'CLASS_ONLY.txt')).read().strip().splitlines()[0] \
        if os.path.exists(os.path.join(run, 'CLASS_ONLY.txt')) else 'CLASS-only profile'
    warnings = [note]
    if np.argmin(d_class) != 0:
        warnings.append('CLASS profile minimum at f = {:.4g}, not at 0'.format(f[np.argmin(d_class)]))
    if np.isfinite(g['sigma']) and g['resid'] > PARABOLA_RESID_WARN:
        warnings.append('profile not parabolic (max residual {:.2f}): FC/CLs/expected unreliable'.format(g['resid']))
    with open(os.path.join(folder, 'limits.txt'), 'w') as handle:
        handle.write(','.join(LIMIT_COLUMNS) + '\n')
        handle.write(','.join(v if isinstance(v, str) else '{:.6g}'.format(v) for v in values) + '\n')
        for warning in warnings:
            handle.write('# WARNING {}\n'.format(warning))
    print(open(os.path.join(folder, 'limits.txt')).read(), end='')


def read_limits(family):
    """(run, mass, {column: value} or None, warnings) for every run of a family, sorted by mass;
    the CLASS-minimised limits.txt where it exists (polish/: all parameters free; else polish_cosmo/:
    cosmology + A_planck free, other nuisances at the PROSPECT best fit -- for eftdes the two agree
    to <= 0.06 in chi^2), else validation/limits.txt (CLASS at the PROSPECT best fits)."""
    runs = glob.glob(os.path.join(PROSPECT, 'm*_{}'.format(family)))
    out = []
    for run in sorted(runs, key=lambda r: float(os.path.basename(r)[1:].split('_')[0])):
        path = next((os.path.join(run, d, 'limits.txt') for d in ('polish', 'polish_cosmo', 'validation')
                     if os.path.exists(os.path.join(run, d, 'limits.txt'))), os.path.join(run, 'validation', 'limits.txt'))
        mass = os.path.basename(run)[1:].split('_')[0]
        if not os.path.exists(path):
            out.append((run, mass, None, []))
            continue
        lines = open(path).read().splitlines()
        if lines[0].startswith('#'):
            out.append((run, mass, None, ['old limits.txt format: rerun validate.py compare']))
            continue
        values = dict(zip(lines[0].split(','), lines[1].split(',')))
        values.setdefault('class_profile', 'at_emulator_bestfit')     # limits.txt written before polishing
        if '/polish_cosmo/' in path and values['class_profile'] == 'minimised':  # (class_only stays)
            values['class_profile'] = 'minimised_cosmo'
        out.append((run, mass, values, [l[len('# WARNING '):] for l in lines[2:]]))
    return out


def summary(family):
    shown = ['f_tilde_95', 'f_tilde_95_wilks', 'f_tilde_95_onesided', 'f_tilde_95_cls',
             'f_tilde_95_expected', 'fhat_over_sigma', 'emu_drift']
    print('(CLASS profile: m = minimised by polish_class.py, a = CLASS at the PROSPECT best fits)')
    print('{:8s} '.format('mass') + ' '.join('{:>11s}'.format(c.replace('f_tilde_95', 'f95') or 'f95') for c in shown) + '  notes')
    for _run, mass, values, warnings in read_limits(family):
        if values is None:
            print('{:8s} ({})'.format(mass, '; '.join(warnings) or 'no validation/limits.txt yet'))
            continue
        print('{:8s} '.format(mass + ' ' + values['class_profile'][0]) + ' '.join('{:>11.5g}'.format(float(values[c])) for c in shown)
              + '  ' + '; '.join(warnings))


def collect(out_path, family):
    """All runs' limits of a family in one CSV. The quoted numbers are the CLASS-corrected ones."""
    header = ('# Profile-likelihood 95% upper limits on f_tilde at fixed accDM mass, family {fam}\n'
              '# (likelihoods and chains: see validate.py / setup_mass.py), from PROSPECT on the CONNECT\n'
              '# emulator named in connect_model, finished in CLASS: class_profile = minimised (CLASS minimum at\n'
              '# each f_tilde, polish_class.py, started from the PROSPECT best fit; minimised_cosmo: only\n'
              '# cosmology + A_planck free, other nuisances at the PROSPECT best fit) or at_emulator_bestfit\n'
              '# (chi^2 recomputed by CLASS at the PROSPECT best fits, not re-minimised).\n'
              '# f_tilde_95: boundary-corrected (Feldman-Cousins) 95% limit, Gaussian near f_tilde = 0\n'
              '#   (Herold, Ferreira & Heinrich 2024, arXiv:2408.07700): the profile against a Delta chi^2\n'
              '#   cutoff that depends on f_tilde/sigma (2.71 near the boundary, 3.84 far from it).\n'
              '# f_tilde_95_wilks / _onesided: Delta chi^2 = 3.84 / 2.71 crossings.\n'
              '# f_tilde_95_cls: asymptotic CLs (= flat-prior Bayesian for a Gaussian profile).\n'
              '# f_tilde_95_expected: median expected FC limit if f_tilde = 0 (sensitivity); _lo2/_lo1/_hi1/_hi2:\n'
              '#   the -2/-1/+1/+2 sigma expected band (FC limit for fhat = -2..+2 sigma, Gaussian).\n'
              '# sigma, fhat_over_sigma, parabola_resid: parabola fit to the CLASS profile (fhat may be < 0).\n'
              '# _emu: the same from the uncorrected emulator profile; emu_drift: range of chi2_emu - chi2_CLASS\n'
              '# (CLASS minimised where class_profile = minimised). class_profile = class_only: no emulator or\n'
              '# PROSPECT run at that mass; CLASS profile started from a neighbouring mass (see warnings).\n'
              '# for 0 <= f_tilde <= f_tilde_95. Written by validate.py collect on {date}.\n'
              .format(fam=family, date=time.strftime('%Y-%m-%d')))
    columns = ['log10m'] + LIMIT_COLUMNS[1:] + ['connect_model', 'warnings']
    rows = []
    for run, mass, values, warnings in read_limits(family):
        if values is None:
            continue
        param_text = open(glob.glob(os.path.join(run, 'm*.param'))[0]).read()
        models = re.findall(r"""^data\.cosmo_arguments\[['"]connect_model['"]\]\s*=\s*['"]([^'"]+)['"]""",
                            param_text, flags=re.M)
        model = models[0] if models else 'none (CLASS only)'
        rows.append([mass] + [values[c] for c in LIMIT_COLUMNS[1:]] + [model, '"{}"'.format('; '.join(warnings))])
    with open(out_path, 'w') as handle:
        handle.write(header + ','.join(columns) + '\n')
        for row in rows:
            handle.write(','.join(row) + '\n')
    print('wrote {} ({} masses)'.format(out_path, len(rows)))


if __name__ == '__main__':
    if len(sys.argv) < 2 or sys.argv[1] not in ('prepare', 'compare', 'compare-polished', 'compare-class-only',
                                                 'summary', 'collect'):
        raise SystemExit(__doc__)
    if sys.argv[1] == 'summary':
        summary(sys.argv[2] if len(sys.argv) > 2 else 'planck_bao')
    elif sys.argv[1] == 'collect':
        fam = sys.argv[2] if len(sys.argv) > 2 else 'planck_bao'
        collect(sys.argv[3] if len(sys.argv) > 3 else os.path.join(PROSPECT, 'limits_profile_{}.csv'.format(fam)), fam)
    else:
        for run_arg in sys.argv[2:]:
            {'prepare': prepare, 'compare': compare,
             'compare-polished': lambda r: compare(r, polished=True),
             'compare-class-only': compare_class_only}[sys.argv[1]](os.path.abspath(run_arg))
