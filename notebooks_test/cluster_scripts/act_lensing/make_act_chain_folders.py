#!/usr/bin/env python
"""Make ACT DR6 lensing chain folders from existing Planck+BAO chain folders (kruk).

For each mass folder in SOURCE, writes TARGET/<mass>/log.param with
- 'Planck_lensing' replaced by 'act_dr6_lenslike_accdm' (actplanck_baseline contains Planck PR4 lensing,
  so keeping Planck 2018 lensing would count it twice), and its path_clik line dropped;
- the likelihood's options from its .data file (MontePython reads them from log.param alone once that
  exists), with data_directory = the folder's data.path['data'];
- alpha_nl and lmax_cut for one of the two set-ups:
    baseline    lmax_cut 339, alpha_nl fixed to 1
    robustness  lmax_cut 763, alpha_nl free, flat on [0, 2] (with one more over_sampling entry)
Nothing else changes, so the folders run with connect_fixed_masses.sh as before, e.g.
    MAIN_FOLDER=fixed_masses/connect/wl_control_act BESTFITS_FOLDER=fixed_masses/connect/wl_control \\
        DRY_RUN=1 ./connect_fixed_masses.sh 13 15.301

    /opt/anaconda3/bin/python make_act_chain_folders.py SOURCE TARGET {baseline,robustness} [MASS ...]
"""
import ast
import os
import sys

NAME = 'act_dr6_lenslike_accdm'
DATA_FILE = os.path.expanduser('~/Workplace/MontePython/montepython/likelihoods/{0}/{0}.data'.format(NAME))
SETUPS = {'baseline': (339, "[1, 1, 1, 0, 1, 'nuisance']"),
          'robustness': (763, "[1, 0, 2, 0.3, 1, 'nuisance']")}


def convert(text, lmax_cut, alpha):
    out, swapped = [], False
    for line in text.splitlines():
        if line.startswith('Planck_lensing.'):
            continue
        if line.startswith('data.experiments'):
            if "'Planck_lensing'" not in line:
                raise ValueError('no Planck_lensing in ' + line)
            line, swapped = line.replace("'Planck_lensing'", "'act_dr6_lenslike_accdm'"), True
        # alpha_nl goes before A_planck: MontePython's group_parameters_in_blocks opens a block for
        # every likelihood holding the current nuisance, and the low-l Planck likelihoods hold
        # A_planck too, so alpha_nl after A_planck would make five blocks (two empty) instead of three
        if line.startswith("data.parameters['A_planck']"):
            out.append("data.parameters['alpha_nl']          = " + alpha)
        out.append(line)
    if not swapped or not any(l.startswith("data.parameters['alpha_nl']") for l in out):
        raise ValueError('no data.experiments or A_planck line')
    # A varying alpha_nl is a new nuisance block, and MontePython requires one over_sampling entry
    # per block; it is as fast to vary as A_planck
    if ast.literal_eval(alpha)[3] != 0:
        i = [k for k, l in enumerate(out) if l.startswith('data.over_sampling')][0]
        factors = ast.literal_eval(out[i].split('=', 1)[1].strip())
        out[i] = 'data.over_sampling = {}'.format(factors + [factors[-1]])
    # MontePython reads likelihood options from log.param alone once it exists, so all of them go here
    data_path = [l.split('=', 1)[1].strip() for l in out if l.startswith("data.path['data']")][0]
    for line in open(DATA_FILE):
        if line.startswith(NAME + '.'):
            key, value = (s.strip() for s in line.split('=', 1))
            value = {NAME + '.data_directory': data_path, NAME + '.lmax_cut': str(lmax_cut)}.get(key, value)
            out.append('{} = {}'.format(key, value))
    return '\n'.join(out) + '\n'


def main(source, target, setup, masses):
    lmax_cut, alpha = SETUPS[setup]
    masses = masses or sorted(m for m in os.listdir(source) if os.path.isfile(os.path.join(source, m, 'log.param')))
    for m in masses:
        folder = os.path.join(target, m)
        if os.path.exists(os.path.join(folder, 'log.param')):
            print('skip {}: log.param exists'.format(folder))
            continue
        with open(os.path.join(source, m, 'log.param')) as f:
            text = convert(f.read(), lmax_cut, alpha)
        os.makedirs(folder, exist_ok=True)
        with open(os.path.join(folder, 'log.param'), 'w') as f:
            f.write(text)
        print('wrote {} ({}: lmax_cut {}, alpha_nl {})'.format(folder, setup, lmax_cut, alpha))


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:])
