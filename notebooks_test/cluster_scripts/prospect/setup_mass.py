#!/usr/bin/env python
"""Set up a PROSPECT profile of f_tilde for one fixed accDM mass (CONNECT emulator).

For each mass M (log10 of m_acc/GeV, written as in the chain folders: 15, 15.301, ...) this creates
~/Workplace/prospect/m<M>_<family>/ with

  m<M>.param  copy of fixed_masses/connect/<chains>/<M>/log.param (emulator, training-box priors),
              with the emulator swapped for <connect_model><suffix> if --model-suffix is given
  m<M>.yaml   PROSPECT input: 12 f_tilde values from 0 to min(SPAN x the chain's f95, F_CAP)
  mcmc/       snapshot of the chain, only if it is still being written (GetDist would otherwise
              read a half-written last line); PROSPECT takes its starting points from the chain

Families (--family):
  planck_bao      Planck+BAO, chains wl_control, starts from the chain
  planck_bao_s8   as planck_bao with the Gaussian S8 likelihood S8_des_y3 (DES-Y3 3x2pt) added
  planck_bao_des  Planck+BAO+DES 3x2pt (eftdes, 60 parameters), chains wl_g, starts from the
                  best fit and covmat in wl_inputs (the chains those runs started from)
  var_a_t_pd      Planck+BAO with the a_t-varying emulators (chains var_a_t/<VAR_A_T_FOLDERS>/<M>),
                  log10a_t_acc fixed at each --log10at value (default: A_T_GRID). One run folder
                  per (mass, a_t): m<M>_at<c>_var_a_t_pd/, with m<M>.param (log.param with a_t fixed),
                  m<M>.yaml, and mcmc/ holding the chain rows (burn-in 30%) with log10 a_t within
                  A_T_HALF_WIDTH of c, without the a_t column (PROSPECT keeps columns of fixed
                  parameters and would start at the row's a_t), plus slice.covmat of the varied
                  parameters from those rows (read by polish_class.py). f95 for the grid is the
                  weighted 95% quantile of f_tilde among those rows.
                  docs/specs/2026-11-18-a-t-profile-likelihood-plan.md in project_monopoles.
  var_a_t_pdw     as var_a_t_pd with Planck+BAO+DES 3x2pt (eftdes): chains var_a_t/connect_k12.1_wl/<M>
                  (1e12: connect_k12.1_cw_wl, 1e13: connect_k12.1_clip_s2_wl), 8 points x 2 repetitions
                  (GRID_SHORT, as planck_bao_des), data/ link for eftdes; folders m<M>_at<c>_var_a_t_pdw/.

Runs with numpy only:
  /opt/anaconda3/bin/python setup_mass.py 11 12 13
  /opt/anaconda3/bin/python setup_mass.py --model-suffix _g 16 16.301
  /opt/anaconda3/bin/python setup_mass.py --family planck_bao_des --grid-chains wl 16
  /opt/anaconda3/bin/python setup_mass.py 12 --family var_a_t_pd --log10at -2.875 -0.876 -0.125   (masses first)

Other fixed transitions (--connect-dir): the chains are in fixed_masses/<dir>/{wl_control,wl,wl_inputs}/
and the run folder is prospect/<dir>/m<M>_<family>/. On Helios (ACCDM_ROOT=$WORK; submit_mass_helios.sh):
  ACCDM_ROOT=$WORK python setup_mass.py --connect-dir connect_k10.0a0.1 11 13 15 17
"""
import argparse
import ast
import glob
import io
import os
import re
import shutil
import time

import numpy as np

# ~/Workplace on kruk; the Helios job scripts (*.sbatch, submit_mass_helios.sh) set ACCDM_ROOT=$WORK
ROOT = os.environ.get('ACCDM_ROOT') or os.path.expanduser('~/Workplace')
FIXED_MASSES = os.path.join(ROOT, 'MontePython/chains/accDM/fixed_masses')
CONNECT_CHAINS = os.path.join(FIXED_MASSES, 'connect')
PROSPECT = os.path.join(ROOT, 'prospect')
CONNECT_CONF = os.path.join(ROOT, 'connect_public/mcmc_plugin/connect.conf')
TRAINED_MODELS = os.path.join(ROOT, 'connect_public/trained_models')
MONTEPYTHON = os.path.join(ROOT, 'MontePython/montepython')

FAMILIES = {
    # family: (chain folders, first one holding the mass wins; start-point folder or None to
    # start from the chain; description)
    'planck_bao': (('wl_control',), None, 'Planck+BAO'),
    # planck_bao plus a Gaussian S8 likelihood (S8_des_y3: DES-Y3 3x2pt 0.776 +- 0.017), the same
    # wl_control param file with S8_des_y3 appended to data.experiments
    'planck_bao_s8': (('wl_control',), None, 'Planck+BAO+S8 (DES-Y3 3x2pt Gaussian)'),
    # wl_g: growth-fixed _g models (>= 1e16); wl: _wl models, unaffected by the growth bug below 1e16
    'planck_bao_des': (('wl_g', 'wl'), 'wl_inputs', 'Planck+BAO+DES 3x2pt'),
    # set up by setup_var_a_t() below: the chains are var_a_t/<VAR_A_T_FOLDERS[family]>/<M>
    'var_a_t_pd': ((), None, 'Planck+BAO, a_t-varying emulator'),
    'var_a_t_pdw': ((), None, 'Planck+BAO+DES 3x2pt, a_t-varying emulator'),
}

# Profile points in units of the grid's span. At 1e15 the Delta chi2 = 3.84 crossing sat at
# 0.7 f95 with SPAN = 2.1, so this brackets it with points on both sides and reaches Delta chi2 ~ 13.
GRID = np.array([0, .14, .28, .42, .63, .84, .98, 1.12, 1.26, 1.47, 1.75, 2.1]) / 2.1
# Planck+BAO+DES costs ~3.5 s per likelihood call (pyfowl on every step, 60 parameters) against
# 23 ms, so it gets 8 points x 2 repetitions (17 MPI ranks) and a long RUN_MIN instead.
GRID_SHORT = np.array([0, .1, .2, .3, .45, .6, .8, 1.0])
FAMILY_GRID = {'planck_bao': (GRID, 3), 'planck_bao_s8': (GRID, 3), 'planck_bao_des': (GRID_SHORT, 2),
               'var_a_t_pd': (GRID, 3), 'var_a_t_pdw': (GRID_SHORT, 2)}   # (grid, repetitions)

# var_a_t_pd(w): chain folder under VAR_A_T_CHAINS per family and mass (with a default per family),
# the a_t grid (centres of 12 slices of 0.25 dex on [-3, 0], plus log10 0.133) and the slice half-width
VAR_A_T_CHAINS = os.path.join(ROOT, 'MontePython/chains/accDM/var_a_t')
VAR_A_T_FOLDERS = {
    'var_a_t_pd': ({'11': 'connect_k12.1_cw', '12': 'connect_k12.1_cw', '13': 'connect_k12.1_clip_s2'},
                   'connect_k12.1'),
    'var_a_t_pdw': ({'12': 'connect_k12.1_cw_wl', '13': 'connect_k12.1_clip_s2_wl'}, 'connect_k12.1_wl'),
}
# --chain-folder with a chain of the other data set: the param file is converted. P+D -> P+D+W takes
# the DES 3x2pt block (eftdes experiment, nuisances, likelihood settings, CLASS settings) from this
# P+D+W log.param; P+D+W -> P+D removes it. Nuisances the start chain lacks come from --nuisance-chain.
PDW_TEMPLATE = os.path.join(VAR_A_T_CHAINS, 'connect_k12.1_cw_wl', '12', 'log.param')
PD_OVER_SAMPLING = '[1, 4]'                 # as in the P+D a_t chains
DES_CLASS_KEYS = ('non linear', 'z_max_pk')  # CLASS settings the eftdes runs add (and ' dTk' in output)
A_T_GRID = [round(-3 + 0.25 * (i + 0.5), 3) for i in range(12)] + [round(float(np.log10(0.133)), 3)]
A_T_HALF_WIDTH = 0.125
A_T_PARAM = 'log10a_t_acc'
MIN_SLICE_ROWS = 200
SPAN = 2.1
F_CAP = 0.95               # the emulators return NaN near f_tilde = 0.99 at 1e16-1e17
BURN_IN = 0.3
LIVE_SECONDS = 3600        # a chain written within this window is snapshotted

YAML = '''\
# PROSPECT profile of f_tilde at m_acc = 1e{mass} GeV, {description}, CONNECT emulator
# {model}. m{mass}.param = {chains}/{mass}/log.param{swap}.
# Grid: f95 = {f95:.5g} from {grid_chains}/{mass} (burn-in {burn:.0%}); values = {grid_text} x min({span} f95, {cap}).
# max_iterations only sets the cooling rate; PROSPECT never stops on its own (no chi2_tolerance),
# so prof.pbs stops it after RUN_MIN minutes and then runs analyse_profile.py.
io:
  jobname: "m{mass}_{family}"
  write: True
  dir: "output/m{mass}"
  overwrite_dir: False
  snapshot_interval: 120.0

run:
  jobtype: "profile"
  mode: "mpi"

kernel:
  type: "montepython"
  param: "m{mass}.param"
  conf: "{conf}"
  path: "{montepython}"

profile:
  parameter: "f_tilde"
  values: [{values}]

  optimiser: "simulated annealing"
  temperature_schedule: "exponential"
  temperature_range: [0.1, 0.001]
  max_iterations: 8
  step_size_schedule: "adaptive"
  step_size_adaptive_interval: [0.19, 0.21]
  step_size_adaptive_multiplier: 0.3
  step_size_adaptive_initial: 0.1
  steps_per_iteration: 2000
  repetitions: {repetitions}

{start}

  plot_profile: True
  plot_Delta_chi2: True
  plot_schedule: True
  detailed_plot: True
  confidence_levels: [0.68, 0.95]
'''

START_CHAIN = '''\
  start_from_mcmc: "{mcmc_root}"
  start_bin_fraction: 0.1'''

START_BESTFIT = '''\
  # every grid point starts here (f_tilde set to the grid value), with this proposal covmat
  start_from_position: "{bestfit}"
  start_from_covmat: "{covmat}"'''


def chain_root(chain_dir):
    """The chain root (prefix before _<k>.txt) with the most data, as fixed_masses.py discover."""
    roots = [p[:-len('.paramnames')] for p in glob.glob(os.path.join(chain_dir, '*.paramnames'))]
    if not roots:
        raise SystemExit('no .paramnames in {}'.format(chain_dir))
    return max(roots, key=lambda r: sum(os.path.getsize(f) for f in glob.glob(r + '_*.txt')))


def chain_files(root):
    return sorted(glob.glob(root + '_[0-9]*.txt'))


def f95_from_chain(root):
    names = [line.split()[0] for line in open(root + '.paramnames')]
    column = names.index('f_tilde') + 2           # weight, -lnL, parameters...
    weights, values = [], []
    for path in chain_files(root):
        with open(path) as handle:            # a live chain may end in a half-written line
            text = handle.read()
        table = np.loadtxt(io.StringIO(text[:text.rfind('\n') + 1]), ndmin=2)
        if len(table) < 10:
            continue
        table = table[int(BURN_IN * len(table)):]
        weights.append(table[:, 0])
        values.append(table[:, column])
    weights, values = np.concatenate(weights), np.concatenate(values)
    order = np.argsort(values)
    cumulative = np.cumsum(weights[order]) / weights.sum()
    return values[order][np.searchsorted(cumulative, 0.95)]


def snapshot_chain(root, destination):
    """Copy a chain that is still being written, cutting each file after its last full line."""
    os.makedirs(destination, exist_ok=True)
    shutil.copy(root + '.paramnames', destination)
    for path in chain_files(root):
        with open(path, 'rb') as handle:
            content = handle.read()
        with open(os.path.join(destination, os.path.basename(path)), 'wb') as handle:
            handle.write(content[:content.rfind(b'\n') + 1])
    return os.path.join(destination, os.path.basename(root))


def check_priors(param_text):
    """Every varied cosmological parameter needs both prior bounds (the emulator's training box)."""
    problems = []
    for line in param_text.splitlines():
        if not line.startswith("data.parameters['"):
            continue
        name = line.split("'")[1]
        fields = [x.strip() for x in line.split('=', 1)[1].strip(' []').split(',')]
        if fields[5].strip("'\" ") == 'cosmo' and float(fields[3]) != 0:
            if 'None' in fields[1:3] or '-1' in fields[1:3]:
                problems.append(name)
    return problems


def swap_model(param_text, suffix):
    """Point every connect_model entry at <model><suffix>; returns the new text and model name."""
    old = [l.split("'")[3] for l in param_text.splitlines()
           if l.startswith("data.cosmo_arguments['connect_model']")][0]
    if not suffix or old.endswith(suffix):
        return param_text, old
    new = old + suffix
    if not os.path.isdir(os.path.join(TRAINED_MODELS, new)):
        raise SystemExit('no trained model {}'.format(new))
    return param_text.replace("'{}'".format(old), "'{}'".format(new)), new


EXTRA_EXPERIMENTS = {'planck_bao_s8': ['S8_des_y3']}


def add_experiments(param_text, extra):
    """Append likelihoods to the data.experiments line."""
    lines = param_text.splitlines(True)
    hits = [i for i, l in enumerate(lines) if l.startswith('data.experiments')]
    if len(hits) != 1:
        raise SystemExit('expected one data.experiments line, found {}'.format(len(hits)))
    i = hits[0]
    current = ast.literal_eval(lines[i].split('=', 1)[1].strip())
    lines[i] = 'data.experiments = {!r}\n'.format(current + [e for e in extra if e not in current])
    return ''.join(lines)


def setup(mass, family, suffix, grid_chains, connect_dir=None):
    chain_folders, inputs, description = FAMILIES[family]
    # --connect-dir: the chains (and wl_inputs) are in fixed_masses/<connect_dir>/ instead of
    # fixed_masses/connect/, and the run folder is prospect/<connect_dir>/m<M>_<family>/, out of
    # reach of validate.py summary/collect (which glob prospect/m*_<family>)
    base = os.path.join(FIXED_MASSES, connect_dir) if connect_dir else CONNECT_CHAINS
    found = [c for c in chain_folders if os.path.isdir(os.path.join(base, c, mass))]
    if not found:
        raise SystemExit('{}: no chains for this mass in {} under {}'.format(mass, chain_folders, base))
    chains = found[0]
    chain_dir = os.path.join(base, chains, mass)
    run_dir = os.path.join(PROSPECT, connect_dir or '', 'm{}_{}'.format(mass, family))
    if os.path.exists(os.path.join(run_dir, 'output', 'm{}'.format(mass))):
        print('skip {}: {} already has output/m{}'.format(mass, run_dir, mass))
        return
    os.makedirs(run_dir, exist_ok=True)

    param_text, model = swap_model(open(os.path.join(chain_dir, 'log.param')).read(), suffix)
    if family in EXTRA_EXPERIMENTS:
        param_text = add_experiments(param_text, EXTRA_EXPERIMENTS[family])
    open_priors = check_priors(param_text)
    if open_priors:
        raise SystemExit('{}: open prior bounds on {}; set them to the training box'.format(mass, open_priors))
    with open(os.path.join(run_dir, 'm{}.param'.format(mass)), 'w') as handle:
        handle.write(param_text)
    # The eftdes (pyfowl) yaml names its data relative to the MontePython root
    # (data/eftdes/...); PROSPECT runs from the run folder, so point data/ there.
    data_link = os.path.join(run_dir, 'data')
    if 'eftdes' in param_text and not os.path.exists(data_link):
        os.symlink(os.path.join(os.path.dirname(MONTEPYTHON), 'data'), data_link)

    if inputs is None:
        root = chain_root(chain_dir)
        newest = max(os.path.getmtime(f) for f in chain_files(root))
        if time.time() - newest < LIVE_SECONDS:
            root = snapshot_chain(root, os.path.join(run_dir, 'mcmc'))
            note = 'live chain, snapshot in mcmc/'
        else:
            note = 'finished chain'
        start = START_CHAIN.format(mcmc_root=root)
    else:
        bestfit = os.path.join(base, inputs, '{}.bestfit'.format(mass))
        covmat = os.path.join(base, inputs, '{}.covmat'.format(mass))
        for path in (bestfit, covmat):
            if not os.path.exists(path):
                raise SystemExit('{}: missing {}'.format(mass, path))
        start = START_BESTFIT.format(bestfit=bestfit, covmat=covmat)
        note = 'start from {}/{}.bestfit'.format(inputs, mass)

    grid_chains = grid_chains or chains
    f95 = f95_from_chain(chain_root(os.path.join(base, grid_chains, mass)))
    top = min(SPAN * f95, F_CAP)
    grid, repetitions = FAMILY_GRID[family]
    values = [float('{:.3g}'.format(v)) for v in grid * top]
    with open(os.path.join(run_dir, 'm{}.yaml'.format(mass)), 'w') as handle:
        handle.write(YAML.format(
            mass=mass, family=family, description=description, model=model, chains=chains,
            swap=' with connect_model -> {}'.format(model) if suffix else '',
            f95=f95, grid_chains=grid_chains, burn=BURN_IN, grid_text=list(np.round(grid, 3)),
            span=SPAN, cap=F_CAP, conf=CONNECT_CONF, montepython=MONTEPYTHON,
            values=', '.join(repr(v) for v in values), start=start, repetitions=repetitions))
    print('{:7s} {:15s} f95={:.5f}  values {} .. {}  ({}; {})'.format(
        mass, family, f95, values[1], values[-1], model, note))


# ---------------------------------------------------------------- var_a_t_pd: a_t fixed per run

def read_chain_rows(root):
    """(names, rows) of every chain file, each after its 30% burn-in; columns weight, -lnL, then
    the .paramnames entries."""
    names = [line.split()[0] for line in open(root + '.paramnames') if line.strip()]
    blocks = []
    for path in chain_files(root):
        with open(path) as handle:
            text = handle.read()
        table = np.loadtxt(io.StringIO(text[:text.rfind('\n') + 1]), ndmin=2)
        if len(table) >= 10:
            blocks.append(table[int(BURN_IN * len(table)):])
    if not blocks:
        raise SystemExit('{}: no chain rows'.format(root))
    return names, np.vstack(blocks)


def weighted_quantile(values, weights, q):
    order = np.argsort(values)
    cumulative = np.cumsum(weights[order]) / weights.sum()
    return values[order][np.searchsorted(cumulative, q)]


def varying_names(param_text):
    """Varied cosmo/nuisance parameters in the param file's order (as validate.varying_names)."""
    names = []
    for line in param_text.splitlines():
        match = re.match(r"data.parameters\['([^']+)'\]\s*=\s*\[(.*)\]", line)
        if match:
            fields = [x.strip() for x in match.group(2).split(',')]
            if float(fields[3]) != 0 and fields[5].strip(" '\"") in ('cosmo', 'nuisance'):
                names.append(match.group(1))
    return names


def fix_a_t(param_text, value, family='var_a_t_pd'):
    """The param text with log10a_t_acc fixed at value (sigma 0), and a header line saying so."""
    pattern = r"^data\.parameters\['{}'\]\s*=.*$".format(re.escape(A_T_PARAM))
    line = "data.parameters['{}'] = [{v}, {v}, {v}, 0, 1, 'cosmo']".format(A_T_PARAM, v=value)
    new_text, count = re.subn(pattern, line, param_text, flags=re.M)
    if count != 1:
        raise SystemExit('expected one {} line in the param file, found {}'.format(A_T_PARAM, count))
    return '# setup_mass.py --family {}: {} fixed at {}\n'.format(family, A_T_PARAM, value) + new_text


def declared_names(param_text):
    return re.findall(r"^data\.parameters\['([^']+)'\]", param_text, flags=re.M)


def experiments(param_text):
    m = re.search(r"^data\.experiments\s*=\s*(\[.*\])", param_text, flags=re.M)
    return ast.literal_eval(m.group(1)) if m else []


def des_nuisances(param_text):
    m = re.search(r"^eftdes\.use_nuisance\s*=\s*(\[.*\])", param_text, flags=re.M)
    return ast.literal_eval(m.group(1)) if m else []


def update_dict(param_text):
    for line in param_text.splitlines():
        if line.startswith('data.cosmo_arguments.update('):
            return ast.literal_eval(line[line.index('{'):line.rindex('}') + 1])
    return {}


def _replace_line(param_text, prefix, new_line):
    out, count = [], 0
    for line in param_text.splitlines():
        if line.startswith(prefix):
            line, count = new_line, count + 1
        out.append(line)
    if count != 1:
        raise SystemExit('expected one line starting {!r}, found {}'.format(prefix, count))
    return '\n'.join(out) + '\n'


def _is_des_line(line, nuisances):
    m = re.match(r"^data\.parameters\['([^']+)'\]", line)
    return (line.startswith('eftdes.') or (m is not None and m.group(1) in nuisances)
            or line.startswith('# 5a. DES') or line.startswith('#-----Likelihood-eftdes'))


def to_pd(param_text):
    """A P+D+W (eftdes) param file as P+D: without the DES experiment, nuisances, likelihood settings
    and the CLASS settings eftdes adds; over_sampling as in the P+D a_t chains."""
    nuisances = set(des_nuisances(param_text))
    text = '\n'.join(l for l in param_text.splitlines() if not _is_des_line(l, nuisances)) + '\n'
    text = _replace_line(text, 'data.experiments', 'data.experiments = {!r}'.format(
        [e for e in experiments(param_text) if e != 'eftdes']))
    text = _replace_line(text, 'data.over_sampling', 'data.over_sampling = ' + PD_OVER_SAMPLING)
    d = update_dict(text)
    for key in DES_CLASS_KEYS:
        d.pop(key, None)
    if 'output' in d:
        d['output'] = d['output'].replace(' dTk', '')
    text = _replace_line(text, 'data.cosmo_arguments.update(', 'data.cosmo_arguments.update({!r})'.format(d))
    return '# setup_mass.py: converted from P+D+W to P+D (DES 3x2pt removed)\n' + text


def to_pdw(param_text, template_text):
    """A P+D param file as P+D+W: experiments, over_sampling, the DES block and the eftdes CLASS
    settings taken from template_text (a P+D+W log.param)."""
    nuisances = set(des_nuisances(template_text))
    des_lines = [l for l in template_text.splitlines() if _is_des_line(l, nuisances)]
    text = _replace_line(param_text, 'data.experiments', 'data.experiments = {!r}'.format(experiments(template_text)))
    over = re.search(r'^data\.over_sampling.*$', template_text, flags=re.M).group(0)
    text = _replace_line(text, 'data.over_sampling', over)
    d, t = update_dict(text), update_dict(template_text)
    for key in DES_CLASS_KEYS:
        if key in t:
            d[key] = t[key]
    if 'output' in t:
        d['output'] = t['output']
    text = _replace_line(text, 'data.cosmo_arguments.update(', 'data.cosmo_arguments.update({!r})'.format(d))
    # The DES block goes before the first nuisance parameter (A_planck), as in the P+D+W files:
    # MontePython's group_parameters_in_blocks counts an extra block when A_planck, which several
    # Planck likelihoods share, is not the last nuisance parameter.
    lines = text.splitlines()
    first = next(i for i, l in enumerate(lines)
                 if re.match(r"^data\.parameters\['[^']+'\]\s*=\s*\[.*'nuisance'\s*\]", l))
    lines[first:first] = des_lines
    return ('# setup_mass.py: converted from P+D to P+D+W (DES 3x2pt block from {})\n'.format(PDW_TEMPLATE)
            + '\n'.join(lines) + '\n')


def connect_model(param_text):
    models = re.findall(r"""^data\.cosmo_arguments\[['"]connect_model['"]\]\s*=\s*['"]([^'"]+)['"]""",
                        param_text, flags=re.M)
    return models[0] if models else 'none'


def setup_var_a_t(mass, log10ats, family='var_a_t_pd', allow_live=False, chain_folder=None,
                  nuisance_chain=None, seed=1):
    per_mass, default = VAR_A_T_FOLDERS[family]
    folder = chain_folder or per_mass.get(mass, default)
    description = FAMILIES[family][2].split(',')[0]
    chain_dir = os.path.join(VAR_A_T_CHAINS, folder, mass)
    root = chain_root(chain_dir)
    newest = max(os.path.getmtime(f) for f in chain_files(root))
    if time.time() - newest < LIVE_SECONDS:
        if not allow_live:
            raise SystemExit('{}: chain written within the last {} s; {} needs a finished chain '
                             '(--allow-live to use it anyway)'.format(chain_dir, LIVE_SECONDS, family))
        # rows are read up to each file's last complete line, and the slice in mcmc/ is a frozen copy
        print('{}: chain written within the last {} s, used anyway (--allow-live)'.format(chain_dir, LIVE_SECONDS))
    chain_text = open(os.path.join(chain_dir, 'log.param')).read()
    has_des, want_des = 'eftdes' in experiments(chain_text), family == 'var_a_t_pdw'
    if has_des and not want_des:
        param_text, converted = to_pd(chain_text), 'P+D+W chain, DES 3x2pt removed'
    elif want_des and not has_des:
        param_text, converted = to_pdw(chain_text, open(PDW_TEMPLATE).read()), 'P+D chain, DES 3x2pt added'
    else:
        param_text, converted = chain_text, ''
    open_priors = check_priors(param_text)
    if open_priors:
        raise SystemExit('{}: open prior bounds on {}; set them to the training box'.format(mass, open_priors))
    names, rows = read_chain_rows(root)
    i_at, i_f = 2 + names.index(A_T_PARAM), 2 + names.index('f_tilde')
    # slice columns: weight, -lnL, then the chain's columns without a_t and without the parameters
    # the converted param file no longer declares (the DES nuisances, P+D+W -> P+D)
    dropped = set(declared_names(chain_text)) - set(declared_names(param_text))
    keep = [0, 1] + [2 + j for j, n in enumerate(names) if n != A_T_PARAM and n not in dropped]
    kept_names = [n for n in names if n != A_T_PARAM and n not in dropped]
    # varied parameters the chain lacks (the DES nuisances, P+D -> P+D+W): drawn from the rows of
    # --nuisance-chain in the same a_t slice, at random (they carry no information on the start chain)
    missing = [n for n in varying_names(fix_a_t(param_text, 0.0, family)) if n not in names]
    if missing:
        if not nuisance_chain:
            raise SystemExit('{}: the chain lacks {} varied parameters ({} ...); give --nuisance-chain'.format(
                chain_dir, len(missing), ', '.join(missing[:3])))
        n_root = chain_root(os.path.join(VAR_A_T_CHAINS, nuisance_chain))
        n_names, n_rows = read_chain_rows(n_root)
        absent = [n for n in missing if n not in n_names]
        if absent:
            raise SystemExit('{}: --nuisance-chain lacks {}'.format(nuisance_chain, absent))
        n_at, n_cols = 2 + n_names.index(A_T_PARAM), [2 + n_names.index(n) for n in missing]
        n_labels = {l.split()[0]: l for l in open(n_root + '.paramnames') if l.strip()}
        converted += '; {} nuisances drawn from var_a_t/{} rows of the same slice'.format(len(missing), nuisance_chain)
    rng = np.random.default_rng(seed)
    model = connect_model(param_text)
    grid, repetitions = FAMILY_GRID[family]

    for value in log10ats:
        tag = '{:.3f}'.format(value)
        run_dir = os.path.join(PROSPECT, 'm{}_at{}_{}'.format(mass, tag, family))
        if os.path.exists(os.path.join(run_dir, 'output', 'm{}'.format(mass))):
            print('skip {} a_t {}: {} already has output/m{}'.format(mass, tag, run_dir, mass))
            continue
        sub = rows[np.abs(rows[:, i_at] - value) <= A_T_HALF_WIDTH + 1e-9]
        if len(sub) < MIN_SLICE_ROWS:
            print('skip {} a_t {}: {} chain rows within {} dex (< {})'.format(
                mass, tag, len(sub), A_T_HALF_WIDTH, MIN_SLICE_ROWS))
            continue
        os.makedirs(os.path.join(run_dir, 'mcmc'), exist_ok=True)

        run_param = fix_a_t(param_text, tag, family)
        with open(os.path.join(run_dir, 'm{}.param'.format(mass)), 'w') as handle:
            handle.write(run_param)
        # as in setup(): the eftdes (pyfowl) yaml names its data relative to the MontePython root
        data_link = os.path.join(run_dir, 'data')
        if 'eftdes' in run_param and not os.path.exists(data_link):
            os.symlink(os.path.join(os.path.dirname(MONTEPYTHON), 'data'), data_link)

        # mcmc/slice: the slice's rows without the a_t column, as one chain getdist can read
        mcmc_root = os.path.join(run_dir, 'mcmc', 'slice')
        table, table_names = sub[:, keep], list(kept_names)
        labels = {l.split()[0]: l for l in open(root + '.paramnames') if l.strip()}
        if missing:
            n_sub = n_rows[np.abs(n_rows[:, n_at] - value) <= A_T_HALF_WIDTH + 1e-9]
            if len(n_sub) < MIN_SLICE_ROWS:
                print('skip {} a_t {}: {} rows of {} within {} dex'.format(mass, tag, len(n_sub), nuisance_chain, A_T_HALF_WIDTH))
                continue
            extra = n_sub[rng.integers(len(n_sub), size=len(sub))][:, n_cols]
            table, table_names = np.hstack([table, extra]), table_names + missing
            labels.update({n: n_labels[n] for n in missing})
        with open(mcmc_root + '.paramnames', 'w') as dst:
            dst.writelines(labels[n] if labels[n].endswith('\n') else labels[n] + '\n' for n in table_names)
        np.savetxt(mcmc_root + '_1.txt', table, fmt='%.10g')
        varied = varying_names(run_param)
        cols = [2 + table_names.index(n) for n in varied]
        cov = np.atleast_2d(np.cov(table[:, cols].T, aweights=table[:, 0]))
        with open(mcmc_root + '.covmat', 'w') as handle:
            handle.write('# ' + ', '.join(varied) + '\n')
            np.savetxt(handle, cov, fmt='%.8e')

        f95 = weighted_quantile(sub[:, i_f], sub[:, 0], 0.95)
        top = min(SPAN * f95, F_CAP)
        values = [float('{:.3g}'.format(v)) for v in grid * top]
        with open(os.path.join(run_dir, 'm{}.yaml'.format(mass)), 'w') as handle:
            handle.write(YAML.format(
                mass=mass, family=family,
                description='{}, log10 a_t = {} fixed; f95 and start points from the chain rows '
                            'with abs(log10 a_t - {}) <= {}{}'.format(description, tag, tag, A_T_HALF_WIDTH,
                                                                     ' ({})'.format(converted) if converted else ''),
                model=model, chains='var_a_t/' + folder,
                swap=' with log10a_t_acc fixed at {}'.format(tag), f95=f95,
                grid_chains='var_a_t/' + folder,
                burn=BURN_IN, grid_text=[float(x) for x in np.round(grid, 3)], span=SPAN, cap=F_CAP, conf=CONNECT_CONF,
                montepython=MONTEPYTHON, values=', '.join(repr(v) for v in values),
                start=START_CHAIN.format(mcmc_root=mcmc_root), repetitions=repetitions))
        print('{:5s} a_t {:7s} rows {:6d}  f95={:.5f}  values {} .. {}  ({}{})'.format(
            mass, tag, len(sub), f95, values[1], values[-1], model, '; ' + converted if converted else ''))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('masses', nargs='+')
    parser.add_argument('--family', choices=sorted(FAMILIES), default='planck_bao')
    parser.add_argument('--model-suffix', default='', help="e.g. _g: use <connect_model>_g")
    parser.add_argument('--grid-chains', default=None,
                        help='chain folder for the grid f95 (default: the family chains)')
    parser.add_argument('--log10at', nargs='+', type=float, default=None,
                        help='var_a_t_pd(w) only: the fixed log10 a_t values (default: A_T_GRID)')
    parser.add_argument('--allow-live', action='store_true',
                        help='var_a_t_pd(w) only: use a chain written within the last LIVE_SECONDS')
    parser.add_argument('--chain-folder', default=None,
                        help='var_a_t_pd(w) only: chain folder under var_a_t/ (default: VAR_A_T_FOLDERS); '
                             'a chain of the other data set converts the param file')
    parser.add_argument('--nuisance-chain', default=None,
                        help='var_a_t_pd(w) only: <folder>/<mass> under var_a_t/ supplying varied parameters '
                             'the chain lacks (e.g. connect_k12.1_cw_wl/12 for the DES nuisances)')
    parser.add_argument('--connect-dir', default=None,
                        help='planck_bao(_des) only: chains in fixed_masses/<dir>/ instead of fixed_masses/connect/ '
                             '(e.g. connect_k10.0a0.1); run folder prospect/<dir>/m<M>_<family>/')
    args = parser.parse_args()
    if args.connect_dir and args.family in VAR_A_T_FOLDERS:
        parser.error('--connect-dir is for the fixed-mass families only')
    for mass_arg in args.masses:
        if args.family in VAR_A_T_FOLDERS:
            setup_var_a_t(mass_arg, args.log10at or A_T_GRID, args.family, args.allow_live,
                          args.chain_folder, args.nuisance_chain)
        else:
            setup(mass_arg, args.family, args.model_suffix, args.grid_chains, args.connect_dir)
