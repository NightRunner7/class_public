#!/usr/bin/env python
"""Delta chi^2 validation of the CONNECT emulator against CLASS.

The question this answers: over the region of parameter space the posterior
actually occupies, how much chi^2 does the emulator get wrong? That number --
not a fractional C_l error -- is what decides whether an emulated posterior is
trustworthy. A weakly-constrained direction whose true signal is Delta chi^2 ~ 2
across its whole prior range cannot survive an emulator whose own scatter is
Delta chi^2 ~ 1.

Three stages, run in order:

  1. extract   read an existing MontePython chain, thin it to N posterior
               samples, write a plain-text points file. numpy only -- runs
               anywhere, including the laptop.

  2. evaluate  for each point, drive MontePython's own likelihood stack and
               record the total chi^2, the per-likelihood breakdown and the
               derived parameters. Run TWICE, once per param file:
                 - the CONNECT param file  (data.path['cosmo'] -> connect_public/mcmc_plugin)
                 - a CLASS param file      (data.path['cosmo'] -> class_accDM)
               These two runs need separate processes: the connect plugin
               shadows the module name 'classy', so they cannot coexist in one
               interpreter.

  3. compare   merge the two result sets, print the Delta chi^2 statistics and
               write a diagnostic figure.

The CLASS-side param file must be a copy of the CONNECT one with exactly two
edits, or the points will not transfer:

    data.path['cosmo'] = '<...>/class_accDM'      # instead of the connect plugin
    # delete the data.cosmo_arguments['connect_model'] line

classy hard-errors on any input CLASS did not read, so a leftover
'connect_model' aborts the CLASS side immediately. Everything else -- the
varying parameter list, the priors, the nuisance block, N_ur, P_k_max, the
q-grid -- must stay byte-identical: any difference there shows up as
"emulator error" that is really a config difference.

CLI, following the nbNN generator conventions (Torque/Maui array, 0-based
index, atomic writes, existing chunks skipped on resubmit):

    python cluster_scripts/emulator_chi2_validation.py extract \
        --chain-dir chains/fixed_masses/connect/11.5 \
        --points points_11.5.txt --number-of-points 500

    python cluster_scripts/emulator_chi2_validation.py evaluate \
        --param chains/fixed_masses/connect/11.5/log.param \
        --points points_11.5.txt --results-dir chi2_connect --list

    qsub -t 0-9 -v 'GENERATOR=cluster_scripts/emulator_chi2_validation.py,\
GEN_ARGS=evaluate --param <...>/log.param --points points_11.5.txt --results-dir chi2_connect' \
        cluster_scripts/submit_template.pbs

    python cluster_scripts/emulator_chi2_validation.py compare \
        --emulator-results chi2_connect --class-results chi2_class \
        --figure emulator_chi2_11.5.pdf

Two MontePython internals this leans on, and where to look if your MP version
differs: initialise() returning (cosmo, data, command_line, success), and
sampler.compute_lkl(cosmo, data) returning the total log-likelihood after
filling data.mcmc_parameters[...]['current'] for the derived parameters.
"""
import argparse
import ast
import glob
import os
import re
import sys
import time

import numpy as np

try:
    from tqdm import tqdm
except ImportError:                                     # cluster env may lack it
    def tqdm(iterable, **kwargs):
        return iterable


# MontePython's sentinel for "rejected before the likelihood was reached".
BOUNDARY_LOGLIKE = -1e30

PARAMETER_LINE = re.compile(
    r"^\s*data\.parameters\[\s*['\"](?P<name>[^'\"]+)['\"]\s*\]\s*=\s*(?P<spec>\[[^\]]*\])",
    re.MULTILINE)


# --------------------------------------------------------------------------
# param-file parsing (standalone: no MontePython import needed for `extract`)
# --------------------------------------------------------------------------

def read_parameter_roles(param_file_path):
    """Return (varying_names, derived_names) in MontePython's column order.

    MP builds mcmc_parameters as an OrderedDict in param-file order and writes
    chain columns as [multiplicity, -logL, *varying, *derived], so file order
    is column order. A parameter is 'varying' when its role is cosmo/nuisance
    AND its sigma (index 3) is non-zero; sigma == 0 means fixed.
    """
    with open(param_file_path) as handle:
        text = handle.read()

    varying_names, derived_names = [], []
    for match in PARAMETER_LINE.finditer(text):
        name = match.group('name')
        try:
            spec = ast.literal_eval(match.group('spec'))
        except (ValueError, SyntaxError):
            raise SystemExit('could not parse data.parameters[{!r}] in {}'.format(
                name, param_file_path))
        sigma, role = spec[3], spec[5]
        if role == 'derived':
            derived_names.append(name)
        elif sigma != 0:
            varying_names.append(name)

    if not varying_names:
        raise SystemExit('no varying parameters found in {}'.format(param_file_path))
    return varying_names, derived_names


# --------------------------------------------------------------------------
# stage 1: extract posterior samples from an existing chain
# --------------------------------------------------------------------------

def extract_points(args):
    param_file_path = args.param or os.path.join(args.chain_dir, 'log.param')
    varying_names, derived_names = read_parameter_roles(param_file_path)
    expected_columns = 2 + len(varying_names) + len(derived_names)
    print('[setup] {} varying + {} derived -> {} chain columns'.format(
        len(varying_names), len(derived_names), expected_columns), flush=True)

    chain_files = sorted(glob.glob(os.path.join(args.chain_dir, '*.txt')))
    if not chain_files:
        raise SystemExit('no *.txt chain files under {}'.format(args.chain_dir))

    kept_blocks = []
    for chain_path in chain_files:
        rows = np.atleast_2d(np.loadtxt(chain_path))
        if rows.size == 0:
            continue
        if rows.shape[1] != expected_columns:
            print('[skip ] {} has {} columns, expected {}'.format(
                os.path.basename(chain_path), rows.shape[1], expected_columns), flush=True)
            continue
        first_kept = int(args.burn_in_fraction * len(rows))
        kept_blocks.append(rows[first_kept:])
        print('[chain] {}: {} rows, {} after burn-in'.format(
            os.path.basename(chain_path), len(rows), len(rows) - first_kept), flush=True)

    if not kept_blocks:
        raise SystemExit('every chain file was skipped -- is --param the right log.param?')
    stacked = np.vstack(kept_blocks)

    # Expand by multiplicity so the draw is distributed as the posterior, not
    # as the list of accepted steps.
    multiplicity = np.maximum(stacked[:, 0].astype(int), 1)
    expanded_row_index = np.repeat(np.arange(len(stacked)), multiplicity)
    if args.number_of_points > len(expanded_row_index):
        raise SystemExit('asked for {} points but the chain holds {} weighted samples'.format(
            args.number_of_points, len(expanded_row_index)))

    random_state = np.random.RandomState(args.seed)
    chosen = random_state.choice(expanded_row_index, size=args.number_of_points, replace=False)
    chosen.sort()

    # Columns 2 .. 2+len(varying) are the sampled values in MP's *unscaled*
    # convention, i.e. exactly what mcmc_parameters[...]['current'] holds.
    point_values = stacked[chosen, 2:2 + len(varying_names)]
    chain_chi_squared = 2.0 * stacked[chosen, 1]

    header = 'chi2_chain ' + ' '.join(varying_names)
    output = np.column_stack([chain_chi_squared, point_values])
    write_table_atomically(args.points, output, header)
    print('[done ] {} points -> {}'.format(args.number_of_points, args.points), flush=True)
    print('        chain chi2 range {:.2f} .. {:.2f}'.format(
        chain_chi_squared.min(), chain_chi_squared.max()), flush=True)


def write_table_atomically(path, array, header):
    directory = os.path.dirname(os.path.abspath(path))
    if directory:
        os.makedirs(directory, exist_ok=True)
    temporary_path = '{}.tmp.{}'.format(path, os.getpid())
    np.savetxt(temporary_path, array, header=header, fmt='%.10e')
    os.replace(temporary_path, path)


def read_points_file(points_path):
    with open(points_path) as handle:
        header_line = handle.readline().lstrip('#').strip()
    column_names = header_line.split()
    values = np.atleast_2d(np.loadtxt(points_path))
    if values.shape[1] != len(column_names):
        raise SystemExit('{}: header names {} columns but the table has {}'.format(
            points_path, len(column_names), values.shape[1]))
    return column_names[1:], values[:, 0], values[:, 1:]   # names, chain chi2, values


# --------------------------------------------------------------------------
# stage 2: evaluate chi^2 at those points through MontePython
# --------------------------------------------------------------------------

def chunk_bounds(number_of_points, chunk_size):
    return [(start, min(start + chunk_size, number_of_points))
            for start in range(0, number_of_points, chunk_size)]


def evaluate_points(args):
    point_names, _, point_values = read_points_file(args.points)
    chunks = chunk_bounds(len(point_values), args.chunk_size)

    if args.list:
        for chunk_index, (start, stop) in enumerate(chunks):
            result_path = chunk_result_path(args.results_dir, chunk_index)
            marker = 'HAVE' if os.path.exists(result_path) else '....'
            print('{:4d}  {}  points {}..{}'.format(chunk_index, marker, start, stop - 1))
        print('# {} chunks of <= {} points -> {}'.format(
            len(chunks), args.chunk_size, args.results_dir))
        return

    selected = list(enumerate(chunks))
    if args.index is not None:
        if not 0 <= args.index < len(chunks):
            raise SystemExit('--index {} out of range (0..{})'.format(args.index, len(chunks) - 1))
        selected = [(args.index, chunks[args.index])]

    cosmo, data = start_montepython(args.param, args.results_dir, args.drop_cosmo_arg)
    varying_names = data.get_mcmc_parameters(['varying'])
    derived_names = data.get_mcmc_parameters(['derived'])
    check_parameter_lists(point_names, varying_names, args.param)
    likelihood_names = sorted(data.lkl.keys())
    print('[setup] {} varying, {} derived, likelihoods: {}'.format(
        len(varying_names), len(derived_names), ', '.join(likelihood_names)), flush=True)

    for chunk_index, (start, stop) in selected:
        result_path = chunk_result_path(args.results_dir, chunk_index)
        if os.path.exists(result_path) and not args.force:
            print('[skip ] chunk {} (exists)'.format(chunk_index), flush=True)
            continue

        print('[chunk] {} -> points {}..{}'.format(chunk_index, start, stop - 1), flush=True)
        rows = []
        chunk_start_time = time.time()
        for point_index in tqdm(range(start, stop), desc='chunk {}'.format(chunk_index)):
            row = evaluate_single_point(
                cosmo, data, point_names, point_values[point_index],
                derived_names, likelihood_names)
            rows.append([point_index] + row)

        header = ('index chi2_total '
                  + ' '.join('derived__' + name for name in derived_names) + ' '
                  + ' '.join('chi2__' + name for name in likelihood_names))
        write_table_atomically(result_path, np.array(rows, dtype=float), header)
        print('[done ] chunk {} in {:.0f} s -> {}'.format(
            chunk_index, time.time() - chunk_start_time, result_path), flush=True)


def chunk_result_path(results_dir, chunk_index):
    return os.path.join(results_dir, 'chi2_chunk{:04d}.txt'.format(chunk_index))


def start_montepython(param_file_path, results_dir, drop_cosmo_args=()):
    """Initialise MP without running a chain, and report which cosmo module it picked.

    drop_cosmo_args are removed from data.cosmo_arguments after the likelihoods have
    initialised, so inputs a likelihood adds there (and the .param cannot remove) stay out.
    The case it exists for: pyfowl (eftdes) always requests 'non linear': 'halofit' but reads
    only pk_lin, and the CONNECT emulators are trained without halofit, so a CLASS twin of a
    DES chain must drop it or Planck's lensed C_l and lensing chi^2 differ by setup, not by
    emulator error."""
    from montepython.initialise import initialise

    work_directory = os.path.join(os.path.abspath(results_dir), '_mp_workdir')
    os.makedirs(work_directory, exist_ok=True)
    custom_command = 'run -p {} -o {} -N 1'.format(
        os.path.abspath(param_file_path), work_directory)
    print('[mp   ] initialise: {}'.format(custom_command), flush=True)

    cosmo, data, _command_line, _success = initialise(custom_command)
    for name in drop_cosmo_args:
        dropped = data.cosmo_arguments.pop(name, None)
        print('[mp   ] drop cosmo argument {!r}: {}'.format(
            name, 'was {!r}'.format(dropped) if dropped is not None else 'not present'), flush=True)

    cosmo_path = data.path.get('cosmo', '')
    uses_emulator = 'connect' in cosmo_path.lower()
    declares_model = 'connect_model' in data.cosmo_arguments
    print('[mp   ] cosmo module: {}  ({})'.format(
        cosmo_path, 'CONNECT emulator' if uses_emulator else 'CLASS'), flush=True)

    if uses_emulator != declares_model:
        raise SystemExit(
            "data.path['cosmo'] says {} but connect_model is {} in cosmo_arguments.\n"
            "The CLASS-side param file must drop the connect_model line (classy rejects\n"
            "inputs CLASS never reads); the CONNECT-side one must keep it.".format(
                'the emulator' if uses_emulator else 'CLASS',
                'present' if declares_model else 'absent'))
    return cosmo, data


def check_parameter_lists(point_names, varying_names, param_file_path):
    if list(point_names) == list(varying_names):
        return
    missing = [name for name in varying_names if name not in point_names]
    extra = [name for name in point_names if name not in varying_names]
    raise SystemExit(
        'the points file and {} disagree on the varying parameters.\n'
        '  missing from points: {}\n'
        '  not varied in param: {}\n'
        'Both param files must vary exactly the same set, or the points do not transfer.\n'
        '(A common cause: m_ncdm__1 has sigma > 0 in one file and 0 in the other.)'.format(
            param_file_path, missing or 'none', extra or 'none'))


def evaluate_single_point(cosmo, data, point_names, point_row,
                          derived_names, likelihood_names):
    """Return [chi2_total, *derived, *chi2_per_likelihood] for one parameter point."""
    import montepython.sampler as sampler

    for name, value in zip(point_names, point_row):
        data.mcmc_parameters[name]['current'] = float(value)
    data.update_cosmo_arguments()
    data.need_cosmo_update = True

    try:
        log_likelihood = sampler.compute_lkl(cosmo, data)
    except Exception as error:                          # CLASS failure, clik failure, ...
        print('\n[fail ] {}: {}'.format(type(error).__name__, error), flush=True)
        try:
            cosmo.struct_cleanup()
        except Exception:
            pass
        return [np.nan] * (1 + len(derived_names) + len(likelihood_names))

    if log_likelihood <= BOUNDARY_LOGLIKE:
        chi_squared_total = np.nan                      # rejected on a prior edge
    else:
        chi_squared_total = -2.0 * log_likelihood

    derived_values = []
    for name in derived_names:
        entry = data.mcmc_parameters[name]
        derived_values.append(entry['current'] * entry['scale'])

    # Per-likelihood breakdown: cheap (CLASS is already computed) and it tells
    # you whether a discrepancy sits in the CMB or in the BAO leg.
    per_likelihood = []
    for name in likelihood_names:
        try:
            per_likelihood.append(-2.0 * data.lkl[name].loglkl(cosmo, data))
        except Exception:
            per_likelihood.append(np.nan)

    try:
        cosmo.struct_cleanup()
    except Exception:
        pass

    return [chi_squared_total] + derived_values + per_likelihood


# --------------------------------------------------------------------------
# stage 3: compare the two result sets
# --------------------------------------------------------------------------

def load_results(results_dir):
    chunk_paths = sorted(glob.glob(os.path.join(results_dir, 'chi2_chunk*.txt')))
    if not chunk_paths:
        raise SystemExit('no chi2_chunk*.txt under {}'.format(results_dir))
    with open(chunk_paths[0]) as handle:
        column_names = handle.readline().lstrip('#').strip().split()
    stacked = np.vstack([np.atleast_2d(np.loadtxt(path)) for path in chunk_paths])
    order = np.argsort(stacked[:, 0])
    return column_names, stacked[order]


def compare_results(args):
    emulator_columns, emulator_rows = load_results(args.emulator_results)
    class_columns, class_rows = load_results(args.class_results)

    common_index, emulator_selection, class_selection = np.intersect1d(
        emulator_rows[:, 0], class_rows[:, 0], return_indices=True)
    if len(common_index) == 0:
        raise SystemExit('the two result sets share no point indices')
    emulator_rows = emulator_rows[emulator_selection]
    class_rows = class_rows[class_selection]
    print('[merge] {} points evaluated on both sides'.format(len(common_index)), flush=True)

    emulator_chi2 = emulator_rows[:, emulator_columns.index('chi2_total')]
    class_chi2 = class_rows[:, class_columns.index('chi2_total')]
    finite = np.isfinite(emulator_chi2) & np.isfinite(class_chi2)
    failed = np.count_nonzero(~finite)
    if failed:
        print('[warn ] dropping {} points where one side failed'.format(failed), flush=True)

    delta_chi_squared = (emulator_chi2 - class_chi2)[finite]
    report_delta_chi_squared(delta_chi_squared)

    point_names, _, point_values = read_points_file(args.points) if args.points else (None, None, None)
    if point_names is not None:
        report_parameter_correlations(
            delta_chi_squared, point_names, point_values[common_index.astype(int)][finite])

    report_derived_shifts(emulator_columns, emulator_rows, class_columns, class_rows, finite)
    report_likelihood_split(emulator_columns, emulator_rows, class_columns, class_rows, finite)

    if args.figure:
        make_figure(args.figure, delta_chi_squared, class_chi2[finite],
                    emulator_columns, emulator_rows, class_columns, class_rows, finite)


def report_delta_chi_squared(delta_chi_squared):
    spread = delta_chi_squared.std()
    print('')
    print('Delta chi^2 = chi2(emulator) - chi2(CLASS), over the posterior')
    print('  mean        {:+.3f}'.format(delta_chi_squared.mean()))
    print('  std         {:.3f}    <- the number that decides usability'.format(spread))
    print('  rms         {:.3f}'.format(np.sqrt(np.mean(delta_chi_squared ** 2))))
    print('  median      {:+.3f}'.format(np.median(delta_chi_squared)))
    print('  68% within  {:.3f}'.format(np.percentile(np.abs(delta_chi_squared), 68)))
    print('  95% within  {:.3f}'.format(np.percentile(np.abs(delta_chi_squared), 95)))
    print('  max |.|     {:.3f}'.format(np.abs(delta_chi_squared).max()))
    print('')
    if spread < 0.2:
        verdict = 'usable: emulator noise is well below the 1-sigma scale'
    elif spread < 1.0:
        verdict = 'marginal: fine for strongly-constrained directions, not for weak ones'
    else:
        verdict = 'NOT usable: emulator noise rivals real likelihood structure'
    print('  verdict: {}'.format(verdict))
    print('')


def report_parameter_correlations(delta_chi_squared, point_names, point_values):
    print('Correlation of Delta chi^2 with each varying parameter (top 8 by |r|):')
    correlations = []
    for column, name in enumerate(point_names):
        column_values = point_values[:, column]
        if column_values.std() == 0:
            continue
        correlations.append((np.corrcoef(column_values, delta_chi_squared)[0, 1], name))
    for correlation, name in sorted(correlations, key=lambda item: -abs(item[0]))[:8]:
        print('  {:+.3f}  {}'.format(correlation, name))
    print('  (a strong correlation means the error is systematic in that direction,')
    print('   which biases the posterior rather than just broadening it)')
    print('')


def report_derived_shifts(emulator_columns, emulator_rows, class_columns, class_rows, finite):
    derived_names = [name for name in emulator_columns if name.startswith('derived__')]
    if not derived_names:
        return
    print('Derived-parameter shift (emulator - CLASS), fractional:')
    for name in derived_names:
        if name not in class_columns:
            continue
        emulator_values = emulator_rows[finite, emulator_columns.index(name)]
        class_values = class_rows[finite, class_columns.index(name)]
        if not np.all(np.isfinite(emulator_values) & np.isfinite(class_values)):
            continue
        relative = emulator_values / class_values - 1.0
        print('  {:<24s} mean {:+.4%}   scatter {:.4%}'.format(
            name.replace('derived__', ''), relative.mean(), relative.std()))
    print('')


def report_likelihood_split(emulator_columns, emulator_rows, class_columns, class_rows, finite):
    likelihood_names = [name for name in emulator_columns if name.startswith('chi2__')]
    if not likelihood_names:
        return
    print('Delta chi^2 split by likelihood (mean +/- std):')
    for name in likelihood_names:
        if name not in class_columns:
            continue
        difference = (emulator_rows[finite, emulator_columns.index(name)]
                      - class_rows[finite, class_columns.index(name)])
        if not np.all(np.isfinite(difference)):
            continue
        print('  {:<32s} {:+.3f} +/- {:.3f}'.format(
            name.replace('chi2__', ''), difference.mean(), difference.std()))
    print('')


def make_figure(figure_path, delta_chi_squared, class_chi2,
                emulator_columns, emulator_rows, class_columns, class_rows, finite):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    plt.rcParams.update({
        'mathtext.fontset': 'stix', 'font.family': 'serif', 'font.size': 11,
        'axes.labelsize': 12, 'legend.fontsize': 9, 'lines.linewidth': 1.5,
        'figure.dpi': 200})
    qual_colors = ['#377eb8', '#ff7f00', '#4daf4a', '#f781bf', '#984ea3']

    sigma8_column = 'derived__sigma8'
    has_sigma8 = sigma8_column in emulator_columns and sigma8_column in class_columns
    panel_count = 3 if has_sigma8 else 2
    figure, axes = plt.subplots(1, panel_count, figsize=(4.4 * panel_count, 3.8))

    axes[0].hist(delta_chi_squared, bins=40, color=qual_colors[0], alpha=0.85)
    axes[0].axvline(0.0, color='0.4', lw=0.8)
    axes[0].set_xlabel(r'$\Delta\chi^2$ (emulator $-$ CLASS)')
    axes[0].set_ylabel('points')
    axes[0].set_title(r'std $= {:.3f}$'.format(delta_chi_squared.std()), fontsize=10)

    axes[1].plot(class_chi2 - class_chi2.min(), delta_chi_squared, 'o',
                 ms=3, color=qual_colors[1], alpha=0.7)
    axes[1].axhline(0.0, color='0.4', lw=0.8)
    axes[1].set_xlabel(r'$\chi^2_{\rm CLASS} - \chi^2_{\rm min}$')
    axes[1].set_ylabel(r'$\Delta\chi^2$')
    axes[1].set_title('is the error worse in the tails?', fontsize=10)

    if has_sigma8:
        emulator_sigma8 = emulator_rows[finite, emulator_columns.index(sigma8_column)]
        class_sigma8 = class_rows[finite, class_columns.index(sigma8_column)]
        relative = emulator_sigma8 / class_sigma8 - 1.0
        axes[2].hist(100.0 * relative, bins=40, color=qual_colors[2], alpha=0.85)
        axes[2].axvline(0.0, color='0.4', lw=0.8)
        axes[2].set_xlabel(r'$\sigma_8$ error [%]')
        axes[2].set_ylabel('points')
        axes[2].set_title(r'mean $= {:+.3f}\%$'.format(100.0 * relative.mean()), fontsize=10)

    for axis in axes:
        axis.grid(alpha=0.25)
    figure.tight_layout()
    figure.savefig(figure_path)
    print('[figure] -> {}'.format(figure_path), flush=True)


# --------------------------------------------------------------------------

def build_parser():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    subparsers = parser.add_subparsers(dest='stage')
    subparsers.required = True

    extract = subparsers.add_parser('extract', help='thin a chain into a points file')
    extract.add_argument('--chain-dir', required=True, help='MontePython chain directory')
    extract.add_argument('--param', default=None,
                         help='param file defining the column order (default <chain-dir>/log.param)')
    extract.add_argument('--points', required=True, help='output points file')
    extract.add_argument('--number-of-points', type=int, default=500)
    extract.add_argument('--burn-in-fraction', type=float, default=0.3)
    extract.add_argument('--seed', type=int, default=20260817)
    extract.set_defaults(function=extract_points)

    evaluate = subparsers.add_parser('evaluate', help='compute chi^2 at the points')
    evaluate.add_argument('--param', required=True, help='MontePython param file (log.param)')
    evaluate.add_argument('--points', required=True)
    evaluate.add_argument('--results-dir', required=True)
    evaluate.add_argument('--chunk-size', type=int, default=50,
                          help='points per array task (default 50)')
    evaluate.add_argument('--list', action='store_true', help='list chunks and exit')
    evaluate.add_argument('--index', type=int, default=None, help='run one chunk (array mode)')
    evaluate.add_argument('--force', action='store_true', help='recompute existing chunks')
    evaluate.add_argument('--drop-cosmo-arg', action='append', default=[], metavar='NAME',
                          help="remove a CLASS input after MP initialises, e.g. 'non linear' "
                               '(eftdes adds halofit; see start_montepython); repeatable')
    evaluate.set_defaults(function=evaluate_points)

    compare = subparsers.add_parser('compare', help='merge and report')
    compare.add_argument('--emulator-results', required=True)
    compare.add_argument('--class-results', required=True)
    compare.add_argument('--points', default=None,
                         help='points file, enables the per-parameter correlation table')
    compare.add_argument('--figure', default=None, help='write a diagnostic figure here')
    compare.set_defaults(function=compare_results)

    return parser


if __name__ == '__main__':
    arguments = build_parser().parse_args()
    sys.exit(arguments.function(arguments))
