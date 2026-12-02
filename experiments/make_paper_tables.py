"""
The tables of the paper, one message each, from the results of
run_experiments.py and gap_baseline.py (experiments/results/*.json), in the
style of make_tables.py. From the repository root:

    python experiments/make_paper_tables.py [RESULTS]

writes, in experiments/tables:

    paper-timings.tex    tab:timings (body): the update against the two
                         recomputations
    paper-steps.tex      tab:steps (appendix): all the filtrations, how many
                         levels change the quotient system, h, the time
    paper-links.tex      tab:links (appendix): links from molecules and
                         proteins against the same rings pulled apart
    paper-benchmark.tex  tab:benchmark (appendix): the larger point clouds,
                         the size the computation handles
"""

import json
import os
import sys
from collections import Counter

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RESULTS = (sys.argv[1] if len(sys.argv) > 1
           else os.path.join(ROOT, 'experiments', 'results'))
TABLES = os.path.join(ROOT, 'experiments', 'tables')


def runs(name):
    with open(os.path.join(RESULTS, name + '.json')) as file:
        return json.load(file)['runs']


R = {}
for n in ('X2', 'Y2', 'X3', 'Y3', 'torus', 'klein', 'rp2w'):
    R.update(runs(n))
M, B, G = runs('molecules'), runs('bigger'), runs('gap')


def num(n):
    return f'{n:,}'.replace(',', r'\,')


def sec(x):
    if x < 0.001:
        return r'${<}\,0.001$'
    if x < 0.0995:
        return f'{x:.3f}'
    if x < 9.95:
        return f'{x:.2f}'
    return f'{x:.1f}'


def st(r, k):
    return r['steps'].get(k, 0)


def changes(r):
    return st(r, 'closure') + st(r, 'restart')


def total(r):
    return sum(r['seconds'][k] for k in ('matching', 'pi1', 'update', 'barcodes_Q'))


def layers(Ls, c):
    out = []
    for k in range(c):
        L = Ls[k] if k < len(Ls) else []
        rank = L.count(0)
        tors = Counter(x for x in L if x)
        parts = ([r'\ZZ' if rank == 1 else rf'\ZZ^{{{rank}}}'] if rank else [])
        parts += [rf'\ZZ/{o}' if m == 1 else rf'(\ZZ/{o})^{{{m}}}'
                  for o, m in sorted(tors.items())]
        out.append(r'\oplus '.join(parts) if parts else '0')
    return '$' + r',\ '.join(out) + '$'


def table(spec, header, groups, caption, label, size = r'\small', colsep = '0.4em',
          place = 'ht'):
    lines = [rf'\begin{{table}}[{place}]', r'    \centering', f'    {size}',
             rf'    \setlength{{\tabcolsep}}{{{colsep}}}',
             r'    \renewcommand{\arraystretch}{1.2}',
             rf'    \begin{{tabular}}{{@{{}}{spec}@{{}}}}', r'        \hline']
    lines += [f'        {h}' for h in header] + [r'        \hline']
    for g in groups:
        lines += [f'        {" & ".join(row)} \\\\' for row in g] + [r'        \hline']
    lines += [r'    \end{tabular}', f'    \\caption{{{caption}}}',
              f'    \\label{{{label}}}', r'\end{table}']
    return '\n'.join(lines)


NAMES = {'X2': r'torus ($X$)', 'Y2': r'$S^2\vee S^1\vee S^1$ ($Y$)',
         'X3': r'torus ($X$)', 'Y3': r'$S^2\vee S^1\vee S^1$ ($Y$)',
         'torus': r'torus ($T$)', 'klein': r'Klein bottle ($K$)',
         'rp2w': r'$S^1\vee\RR P^2$ ($P$)',
         'borromean_molecule': 'Borromean rings',
         'detached_rings': r'\quad pulled apart',
         'catenane_molecule': '{[2]}catenane',
         'detached_catenane': r'\quad pulled apart'}
RIPS = ['X3', 'Y3', 'klein', 'rp2w']
MOL = ['borromean_molecule', 'catenane_molecule']


def run(n):
    return R[n] if n in R else M[n]


# --- body: the update against the recomputations
def trow(n):
    r, g = run(n), G[n]
    return [NAMES[n], num(r['cells']), num(r['levels']), str(changes(r)),
            sec(r['seconds']['update']), sec(r['seconds']['from_scratch']),
            sec(g['seconds_nq_changed'])]


timings = table(
    'l r r r r r r',
    [r' & cells & levels & changes & update & recomputation & \textsf{nq} \\'],
    [[trow(n) for n in RIPS], [trow(n) for n in MOL]],
    r'The update of \cref{alg:persistent-lcs} against two recomputations of the '
    r'nilpotent quotients. Layers up to the class $3$. Changes: levels where the '
    r'quotient system changes. Times in seconds of the update, of our recomputation '
    r'at every level where critical cells enter, and of \textsf{nq} of \textsf{GAP} '
    r'where the presentation changes.',
    'tab:timings', place = 't', colsep = '0.35em')

# --- appendix: one table for all the filtrations, grouped by experiment
GROUPS = [(r'Point clouds, scales $54$ to $66$', ['X3', 'Y3']),
          (r'Torsion, scales $54$ to $68$', ['torus', 'klein', 'rp2w']),
          (r'Molecules', ['borromean_molecule', 'detached_rings', 'catenane_molecule',
                          'detached_catenane'])]


def srow(n):
    r = run(n)
    return [NAMES[n], num(r['cells']), num(r['levels']), num(st(r, 'unchanged')),
            str(st(r, 'closure')), str(st(r, 'restart')), str(r['h']), sec(total(r))]


blocks = [[[rf'\multicolumn{{8}}{{@{{}}l}}{{\textit{{{title}}}}}']]
          + [srow(n) for n in names] for title, names in GROUPS]
steps = table(
    'l r r r r r r r',
    [r' & cells & levels & unchanged & closures & restarts & $h$ & time \\'], blocks,
    r'The filtrations of \cref{sec:experiments} and the [2]catenane: the numbers of '
    r'levels that leave the quotient system unchanged, '
    r'that need a normal closure and that need a restart, the largest number $h$ of '
    r'generators of a quotient system, '
    r'and the time in seconds of the whole computation after the construction of the '
    r'complex (median of five runs). All the layers are computed up to the class $3$.',
    'tab:steps', colsep = '0.45em')

# --- appendix: links
LINKS = [('Borromean rings', 'COD 1566755', M['borromean_molecule'],
          M['detached_rings']),
         ('{[2]}catenane', 'COD 1566753', M['catenane_molecule'],
          M['detached_catenane']),
         ('Solomon link', 'COD 4128336', B['solomon_molecule'], B['solomon_detached']),
         ('Star of David', 'COD 1551402', B['star_of_david_molecule'],
          B['star_of_david_detached']),
         ('chainmail, $12$ rings', 'COD 1551478', B['chainmail_molecule'],
          B['chainmail_detached']),
         ('Hopf link', 'PDB 2IBP', B['hopf_protein'], B['hopf_protein_detached']),
         ('Solomon link', 'PDB 5A3L', B['solomon_protein'],
          B['solomon_protein_detached'])]
links = table(
    'l l r r l l', [r' & source & cells & levels & linked & pulled apart \\'],
    [[[l, s, num(a['cells']), num(a['levels']), layers(a['layers_last'], 3),
       layers(d['layers_last'], 3)] for l, s, a, d in LINKS]],
    r'Complements of links from crystal structures (COD) and proteins (PDB): the '
    r'first three layers at the last level, '
    r'for the linked rings and for the same rings pulled apart. Cells and levels of '
    r'the filtration of the linked rings.',
    'tab:links', size = r'\footnotesize', colsep = '0.35em')

# --- appendix: benchmark
BENCH = [('roadmap_dragon_1000', 'dragon'), ('roadmap_dragon_2000', 'dragon'),
         ('roadmap_klein_bottle', 'Klein bottle'),
         ('roadmap_random', r'random, $\RR^8$'), ('roadmap_vicsek', 'Vicsek model')]
bench = table(
    'l r r r r r r r',
    [r' & points & cells & levels & $\BB_1$ & $\BB_2$ & total & \textsf{GUDHI} \\'],
    [[[l, num(B[n]['points']), num(B[n]['cells']), num(B[n]['levels']),
       num(len(B[n]['bars']['Q,1'])), num(len(B[n]['bars']['Q,2'])),
       sec(total(B[n])), sec(B[n]['seconds']['gudhi'])] for n, l in BENCH]],
    r'Vietoris--Rips filtrations of point clouds of the benchmark of '
    r'\cite{otter-roadmap}, up to the class $2$: the numbers of bars of $\BB_1$ and '
    r'$\BB_2$ over $\QQ$, '
    r'the total time in seconds of the computation, and the time of persistent '
    r'homology with \textsf{GUDHI} on the same filtration (one run).',
    'tab:benchmark')

for name, t in [('timings', timings), ('steps', steps), ('links', links),
                ('benchmark', bench)]:
    os.makedirs(TABLES, exist_ok = True)
    with open(os.path.join(TABLES, f'paper-{name}.tex'), 'w') as file:
        file.write(t + '\n')
print(timings)
print(links)
print('GAP at every critical level, Rips:',
      [round(G[n]['seconds_nq'], 1) for n in ('X2', 'Y2', 'X3', 'Y3', 'torus', 'klein',
                                               'rp2w')])
