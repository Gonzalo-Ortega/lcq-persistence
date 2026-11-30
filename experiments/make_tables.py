"""
The tables of the experiments, from the results of run_experiments.py and
gap_baseline.py. From the repository root:

    python experiments/make_tables.py

writes, in experiments/tables, each one as a LaTeX table (in the style of
the paper: \\hline rules, thin spaces in the thousands) and all of them in
tables.md:

    table-rips.tex         the Rips filtrations X2, Y2, klein and rp2w:
                           cells, levels, class, restarts, normal closures,
                           h, and the times of the incremental update and of
                           the recomputation from scratch
    table-rips-all.tex     all seven Rips filtrations, with the first scale,
                           the unchanged levels and the time of every stage
    table-stage-times.tex  the molecular filtrations and the small examples:
                           the time of every stage, persistent homology with
                           GUDHI, and GAP's nq at every level where critical
                           cells enter
    table-baselines.tex    the incremental update against the two
                           recomputations: this implementation from scratch,
                           and GAP's nq
    table-bigger.tex       the bigger examples, with their layers at the
                           last level

Times are in seconds, the median of the runs of the results (one run for the
bigger examples and for GAP). The names of the rows are those of LABELS.
"""

import json
import os
from collections import Counter

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RESULTS = os.path.join(ROOT, 'experiments', 'results')
TABLES = os.path.join(ROOT, 'experiments', 'tables')

LABELS = {
    'X2': '$X$', 'Y2': '$Y$', 'X3': '$X$', 'Y3': '$Y$', 'torus': '$T$',
    'klein': '$K$', 'rp2w': '$P$',
    'borromean_molecule': 'Interlocked rings', 'detached_rings': 'Detached rings',
    'catenane_molecule': 'Catenane', 'detached_catenane': 'Detached catenane',
    'handmade_torus': 'Torus (CW)', 'handmade_wedge': 'Wedge (CW)',
    'unlink_complement': 'Unlink', 'hopf_chain_complement': 'Chain',
    'borromean_complement': 'Borromean',
}
BODY = ['X2', 'Y2', 'klein', 'rp2w']
ALL = ['X2', 'Y2', 'X3', 'Y3', 'torus', 'klein', 'rp2w']
MOLECULES = ['borromean_molecule', 'detached_rings', 'catenane_molecule',
             'detached_catenane']
HANDMADE = ['handmade_torus', 'handmade_wedge']
LINKS = ['unlink_complement', 'hopf_chain_complement', 'borromean_complement']


def load(name):
    path = os.path.join(RESULTS, f'{name}.json')
    if not os.path.exists(path):
        return None
    with open(path) as file:
        return json.load(file)


def run_of(name):
    """The record of a run of run_experiments.py, by its name (the links up
    to class 3)."""
    if name in ALL:
        return load(name)['runs'][name]
    if name in MOLECULES:
        return load('molecules')['runs'][name]
    if name in HANDMADE:
        return load('handmade')['runs'][name]
    if name in LINKS:
        return load('links')['runs'][f'{name},3']
    return load('bigger')['runs'][name]


def gap_of(name):
    """The record of gap_baseline.py for a run, or {} without it."""
    gap = load('gap')
    runs = gap['runs'] if gap else {}
    return runs.get(f'{name},3' if name in LINKS else name, {})


def number(n, tex):
    return f'{n:,}'.replace(',', r'\,' if tex else ',')


def seconds(t, tex):
    if t is None:
        return '--' if tex else '–'
    if t < 0.001:
        return r'${<}\,0.001$' if tex else '< 0.001'
    return f'{t:.3f}' if t < 1 else f'{t:.2f}'


def bold(text, tex):
    return rf'\textbf{{{text}}}' if tex else f'**{text}**'


def scale(x):
    return f'{x:g}'


def total(run):
    """The time of the pipeline over Q: matching, nested presentations,
    incremental update and barcodes."""
    s = run['seconds']
    return s['matching'] + s['pi1'] + s['update'] + s['barcodes_Q']


def group(invariants, tex):
    """An abelian group from its invariants (torsion, then a 0 per Z)."""
    if not invariants:
        return '0'
    z = r'\mathbb{Z}' if tex else 'Z'
    power = lambda base, n: base if n == 1 else (f'{base}^{{{n}}}' if tex
                                                 else f'{base}^{n}')
    torsion = Counter(d for d in invariants if d)
    parts = [power(f'({z}/{d})' if m > 1 else f'{z}/{d}', m)
             for d, m in sorted(torsion.items())]
    if invariants.count(0):
        parts.append(power(z, invariants.count(0)))
    return (r' \oplus ' if tex else ' + ').join(parts)


def last_layers(run, tex):
    # the layers 1, ..., class at the last level (the trailing trivial ones
    # are left out of the results)
    layers = run['layers_last'] + [[]] * (run['class'] - len(run['layers_last']))
    text = (r',\ ' if tex else ', ').join(group(layer, tex) for layer in layers)
    return f'${text}$' if tex else text


def rips_rows(names, columns, tex):
    rows = []
    for name in names:
        run = run_of(name)
        steps, s = run['steps'], run['seconds']
        values = {
            'first scale': scale(run['first_scale']),
            'cells': number(run['cells'], tex), 'levels': number(run['levels'], tex),
            'class': str(run['class']), 'restarts': str(steps.get('restart', 0)),
            'closures': str(steps.get('closure', 0)),
            'unchanged': number(steps.get('unchanged', 0), tex), 'h': str(run['h']),
            'matching': seconds(s['matching'], tex), 'pi1': seconds(s['pi1'], tex),
            'update': seconds(s['update'], tex),
            'barcodes': seconds(s['barcodes_Q'], tex),
            'recomputation': seconds(s['from_scratch'], tex),
        }
        rows.append([LABELS[name]] + [values[c] for c in columns])
    return rows


def stage_rows(tex):
    # the molecules stage by stage; the small examples only in total (their
    # stages take less than a millisecond)
    groups = []
    for names in (MOLECULES, HANDMADE + LINKS):
        rows = []
        for name in names:
            run, gap = run_of(name), gap_of(name)
            s = run['seconds']
            stages = [seconds(s[k], tex)
                      for k in ('matching', 'pi1', 'update', 'barcodes_Q')]
            if names is not MOLECULES:
                stages = [''] * 4
            rows.append([
                LABELS[name], number(run['cells'], tex), number(run['levels'], tex),
                seconds(s.get('gudhi'), tex), *stages,
                bold(seconds(total(run), tex), tex),
                seconds(gap.get('seconds_build'), tex),
                seconds(gap.get('seconds_nq'), tex),
            ])
        groups.append(rows)
    return groups


def baseline_rows(tex):
    rows = []
    for name in ALL + MOLECULES:
        run, gap = run_of(name), gap_of(name)
        rows.append([
            LABELS[name] if tex else f'`{name}`', number(run['levels'], tex),
            str(run['class']), number(gap['nq_calls'], tex) if gap else '–',
            seconds(run['seconds']['update'], tex),
            seconds(run['seconds']['from_scratch'], tex),
            seconds(gap.get('seconds_build'), tex), seconds(gap.get('seconds_nq'), tex),
            str(gap.get('changed_levels', '–')),
            seconds(gap.get('seconds_nq_changed'), tex),
        ])
    return rows


def bigger_rows(tex):
    bigger = load('bigger')
    if bigger is None:
        return []
    rows = []
    for name, run in bigger['runs'].items():
        label = name.replace('_', r'\_') if tex else f'`{name}`'
        rows.append([
            label, run['data'], number(run['points'], tex), number(run['cells'], tex),
            number(run['levels'], tex), str(run['class']), str(run['h']),
            seconds(run['seconds']['gudhi'], tex), bold(seconds(total(run), tex), tex),
            last_layers(run, tex),
        ])
    return rows


HEADERS = {
    'first scale': 'first scale', 'cells': 'cells', 'levels': 'levels',
    'class': 'class', 'restarts': 'restarts', 'closures': 'closures',
    'unchanged': 'unchanged', 'h': '$h$', 'matching': 'matching', 'pi1': r'$\pi_1$',
    'update': 'update', 'barcodes': 'barcodes', 'recomputation': 'recomputation',
}
# shorter headers for the wide appendix table
SHORT = {'first scale': 'scale', 'recomputation': 'scratch'}
BODY_COLUMNS = ['cells', 'levels', 'class', 'restarts', 'closures', 'h', 'update',
                'recomputation']
ALL_COLUMNS = ['first scale', 'cells', 'levels', 'class', 'restarts', 'closures',
               'unchanged', 'h', 'matching', 'pi1', 'update', 'barcodes',
               'recomputation']
STAGE_HEADER = ['', 'cells', 'levels', 'GUDHI', 'matching', r'$\pi_1$', 'update',
                'barcodes', r'\textbf{total}', 'build', r'\texttt{nq}']
BASELINE_HEADER = ['', 'levels', 'class', r'\texttt{nq} calls', 'update',
                   'from scratch', 'build', r'\texttt{nq}', 'levels',
                   r'\texttt{nq}']
BIGGER_HEADER = ['', 'data', 'points', 'cells', 'levels', 'class', '$h$', 'GUDHI',
                 r'\textbf{total}', 'layers at the last level']


def latex(columns_spec, header_lines, groups, caption, label, size = r'\small',
          colsep = '0.35em'):
    lines = [
        r'\begin{table}[htbp]', r'    \centering', f'    {size}',
        rf'    \setlength{{\tabcolsep}}{{{colsep}}}',
        r'    \renewcommand{\arraystretch}{1.2}',
        rf'    \begin{{tabular}}{{@{{}}{columns_spec}@{{}}}}', r'        \hline',
    ]
    lines += [f'        {line}' for line in header_lines] + [r'        \hline']
    for rows in groups:
        lines += ['        ' + ' & '.join(row) + r' \\' for row in rows]
        lines.append(r'        \hline')
    lines += [r'    \end{tabular}', f'    \\caption{{{caption}}}',
              f'    \\label{{{label}}}',
              r'\end{table}', '']
    return '\n'.join(lines)


def markdown(title, header, groups):
    lines = [f'### {title}', '', '| ' + ' | '.join(header) + ' |',
             '|' + ' --- |' * len(header)]
    for rows in groups:
        lines += ['| ' + ' | '.join(row) + ' |' for row in rows]
    return '\n'.join(lines + [''])


def main():
    os.makedirs(TABLES, exist_ok = True)
    repeats = load('X2').get('repeats', 1)
    caption_rips = (
        'Rips filtrations of point clouds, up to the class of the table: the '
        'number of '
        'restarts and normal closures of the incremental computation, the '
        'largest number $h$ of generators of a quotient system, and the times '
        'in seconds of the incremental update and of the recomputation of the '
        'nilpotent quotients from scratch at every level where critical cells '
        f'enter (median of {repeats} runs).')
    tables = {
        'table-rips.tex': latex(
            'l ' + 'r ' * len(BODY_COLUMNS),
            [' & '.join([''] + [HEADERS[c] for c in BODY_COLUMNS]) + r' \\'],
            [rips_rows(BODY, BODY_COLUMNS, True)], caption_rips, 'tab:exp-rips'),
        'table-rips-all.tex': latex(
            'l ' + 'r ' * len(ALL_COLUMNS),
            [' & '.join([''] + [SHORT.get(c, HEADERS[c]) for c in ALL_COLUMNS])
             + r' \\'],
            [rips_rows(ALL, ALL_COLUMNS, True)],
            'All the Rips filtrations: the first scale, the numbers of restarts, '
            'normal closures and unchanged levels, and the time in seconds of '
            r'every stage: the matching, the nested presentations of $\pi_1$, the '
            r'incremental update, the barcodes over $\QQ$ and the recomputation '
            f'from scratch (median of {repeats} runs).', 'tab:exp-rips-all',
            size = r'\footnotesize', colsep = '0.3em'),
        'table-stage-times.tex': latex(
            'l ' + 'r ' * 10,
            [(r'& & & & \multicolumn{5}{c}{\texttt{lcq-persistence}} & '
              r'\multicolumn{2}{c}{GAP} \\'),
             r'\cline{5-9} \cline{10-11}',
             ' & '.join(STAGE_HEADER) + r' \\'],
            stage_rows(True),
            'Times of the molecular filtrations and of the small examples, in '
            r'seconds, up to $\lcq_3$. \texttt{lcq-persistence}: the stages of the '
            'pipeline over $\\QQ$ (for the small examples, only the total), '
            f'median of {repeats} runs. GUDHI: persistent homology of the '
            'complement of the union of balls (by Alexander duality, on the alpha '
            "complex). GAP: \\texttt{nq} from scratch at every level where "
            'critical cells enter, on the presentations of the same matching, '
            'with the time to build them apart (one run).',
            'tab:exp-stage-times'),
        'table-baselines.tex': latex(
            'l ' + 'r ' * 9,
            [(r'& & & & \multicolumn{2}{c}{\texttt{lcq-persistence}} & '
              r'\multicolumn{2}{c}{GAP} & \multicolumn{2}{c}{GAP, changes} \\'),
             r'\cline{5-6} \cline{7-8} \cline{9-10}',
             ' & '.join(BASELINE_HEADER) + r' \\'],
            [baseline_rows(True)],
            'The incremental update against two recomputations, in seconds: '
            'Nickel\'s algorithm of \\texttt{lcq-persistence} from scratch, and '
            "GAP's \\texttt{nq} (one session, the time to build the presentations "
            'apart), both at every level where critical cells enter, on the '
            'presentations of the same matching, freely and cyclically reduced, '
            'without the trivial and repeated relators. Neither computes the '
            'maps between the levels. GAP, changes: \\texttt{nq} only at the '
            'levels where the reduced presentation changes.', 'tab:exp-baselines',
            size = r'\footnotesize', colsep = '0.3em'),
    }
    rows = bigger_rows(True)
    if rows:
        tables['table-bigger.tex'] = latex(
            'l l ' + 'r ' * 7 + 'l ', [' & '.join(BIGGER_HEADER) + r' \\'], [rows],
            'The bigger examples, up to $\\lcq_3$ (up to $\\lcq_2$ for the Rips '
            'filtrations of the benchmark), one run each. GUDHI: persistent '
            'homology of the same filtration (of the complement of the balls, or '
            'of the Rips 2-skeleton). Total: the pipeline of '
            '\\texttt{lcq-persistence} over $\\QQ$, in seconds. The layers at the '
            'last level are given with their torsion.', 'tab:exp-bigger',
            size = r'\footnotesize', colsep = '0.3em')
    for name, text in tables.items():
        with open(os.path.join(TABLES, name), 'w') as file:
            file.write(text)
        print('saved', os.path.join(TABLES, name))

    plain = lambda c: HEADERS[c].replace('$', '').replace('\\pi_1', 'π1')
    md = [
        '# Tables of the experiments', '',
        (f'Made by `make_tables.py` from `results/`. Times in seconds, the median '
         f'of {repeats} runs (one run for GAP and for the bigger examples).'), '',
        markdown('Rips filtrations (body)', ['run'] + [plain(c) for c in BODY_COLUMNS],
                 [rips_rows(BODY, BODY_COLUMNS, False)]),
        markdown('All the Rips filtrations', ['run'] + [plain(c) for c in ALL_COLUMNS],
                 [rips_rows(ALL, ALL_COLUMNS, False)]),
        markdown('Stage times', ['example', 'cells', 'levels', 'GUDHI', 'matching',
                                 'π1', 'update', 'barcodes', 'total', 'GAP build',
                                 'GAP nq'], stage_rows(False)),
        markdown('Baselines', ['run', 'levels', 'class', 'nq calls', 'update',
                               'from scratch', 'GAP build', 'GAP nq',
                               'changed levels', 'GAP nq on those'],
                 [baseline_rows(False)]),
        markdown('Bigger examples', ['example', 'data', 'points', 'cells', 'levels',
                                     'class', 'h', 'GUDHI', 'total',
                                     'layers at the last level'],
                 [bigger_rows(False)]),
    ]
    with open(os.path.join(TABLES, 'tables.md'), 'w') as file:
        file.write('\n'.join(md))
    print('saved', os.path.join(TABLES, 'tables.md'))


if __name__ == '__main__':
    main()
