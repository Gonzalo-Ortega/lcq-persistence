"""
Compares the results of run_experiments.py and gap_baseline.py
(experiments/results/*.json) with the values that the paper and the notes
state. From the repository root:

    python experiments/check_results.py

prints every check with where its value is stated, the value expected, the
value obtained and PASS or FAIL, writes the same table to
experiments/results/checks.md, and exits with status 1 if a check fails or
its result is missing. Scales are compared rounded to two decimals; bars
are [birth, death], with death None for the bars still alive at the last
level. When the paper changes, its new values go here.

The places ("where") are those of the paper (Section 6 and Appendix E),
"new" for the experiments that its Section 6 is to describe, and "notes"
for the bigger examples, which are only in the notes.
"""

import json
import os
import sys
from collections import Counter

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RESULTS = os.path.join(ROOT, 'experiments', 'results')

# run: (cells, levels, restarts, closures, unchanged, h). Every run also
# has one full step, its first level.
STEPS = {
    'X2': (63496, 3880, 1, 16, 3862, 153),
    'Y2': (44262, 2984, 1, 13, 2969, 105),
    'X3': (63496, 2464, 0, 4, 2459, 55),
    'Y3': (44262, 1834, 1, 2, 1830, 30),
    'torus': (100391, 3810, 0, 5, 3804, 91),
    'klein': (99814, 3801, 0, 5, 3795, 91),
    'rp2w': (73225, 2832, 0, 2, 2829, 14),
}
# the generators and relators of the first level (X2: "27 generators and
# about 8000 relators"; Y2 has 25 generators, the 27 of the paper is X2's)
FIRST_LEVEL = {'X2': (27, 7993), 'Y2': (25, 5796)}

# run: {field: [(bars, infinite bars) of lcq_1, lcq_2, lcq_3]}
TORSION = {
    'torus': {'Q': [(6, 2), (15, 0), (70, 0)], 'F3': [(6, 2), (15, 0), (70, 0)],
              'F2': [(6, 2), (15, 0), (70, 0)]},
    'klein': {'Q': [(6, 1), (15, 0), (70, 0)], 'F3': [(6, 1), (15, 0), (70, 0)],
              'F2': [(6, 2), (15, 1), (70, 1)]},
    'rp2w': {'Q': [(3, 1), (3, 0), (8, 0)], 'F3': [(3, 1), (3, 0), (8, 0)],
             'F2': [(3, 2), (3, 1), (8, 2)]},
}

# persistent homology: run: (infinite bars of H_1, of H_2)
HOMOLOGY = {
    'torus,F2': (2, 1), 'klein,F2': (2, 1), 'rp2w,F2': (2, 1),
    'torus,F3': (2, 1), 'klein,F3': (1, 0), 'rp2w,F3': (1, 0),
}

# the hand-made filtrations: {layer: bars}, in levels
HANDMADE = {
    'handmade_torus': {1: [[0, None], [1, None]], 2: [[1, 2]], 3: [[1, 2], [1, 2]]},
    'handmade_wedge': {1: [[0, None], [1, None]], 2: [[1, None]],
                       3: [[1, None], [1, None]]},
}

# links: the ranks of the layers 1 to 5 at level 0
LINK_LAYERS = {
    'unlink_complement': [3, 3, 8, 18, 48],
    'hopf_chain_complement': [3, 1, 2, 3, 6],
    'borromean_complement': [3, 3, 6, 12, 30],
}
# links: {layer: [((birth, death), number of bars), ...]}, in levels
LINK_B1 = [((0, 1), 1), ((0, 2), 1), ((0, None), 1)]
LINK_BARS = {
    'unlink_complement': {1: LINK_B1, 2: [((0, 1), 2), ((0, 2), 1)],
                          3: [((0, 1), 6), ((0, 2), 2)]},
    'hopf_chain_complement': {1: LINK_B1, 2: [((0, 1), 1)], 3: [((0, 1), 2)]},
    'borromean_complement': {1: LINK_B1, 2: [((0, 1), 2), ((0, 2), 1)],
                             3: [((0, 1), 4), ((0, 2), 2)]},
}

# the molecular pairs: (interlocked, pulled apart, the barcodes that are
# the same, the barcodes that differ), and the numbers of bars
MOLECULES = ['borromean_molecule', 'detached_rings', 'catenane_molecule',
             'detached_catenane']
MOLECULE_PAIRS = [
    ('borromean_molecule', 'detached_rings', ['H1', 'H2', 'Q,1', 'Q,2'], ['Q,3']),
    ('catenane_molecule', 'detached_catenane', ['H1', 'H2', 'Q,1'], ['Q,2']),
]
MOLECULE_LEVELS = {'borromean_molecule': 97, 'detached_rings': 98}
MOLECULE_COUNTS = {
    'borromean_molecule': {'Q,1': (21, 3), 'Q,2': (66, 3), 'Q,3': (294, 6)},
    'detached_rings': {'Q,1': (21, 3), 'Q,2': (66, 3), 'Q,3': (296, 8)},
    'catenane_molecule': {'Q,2': (136, 0)}, 'detached_catenane': {'Q,2': (137, 1)},
}

# the bigger examples (the earlier run of the timings notebook): cells,
# levels, and the layers at the last level as [rank, torsion]
Z2, LINK = [2, []], [[2, []], [1, []], [2, []]] # Z^2; an unlink of two rings
BIGGER = {
    'solomon_molecule': (6065, 175, [Z2, [0, [2]], [0, [2, 2]]]),
    'solomon_detached': (6025, 175, LINK),
    'star_of_david_molecule': (39141, 761, [Z2, [0, [3]], [0, [3, 3]]]),
    'star_of_david_detached': (40629, 761, LINK),
    'chainmail_molecule': (279885, 488, [[12, []], [66, []], [567, []]]),
    'chainmail_detached': (257489, 530, [[12, []], [66, []], [572, []]]),
    'hopf_protein': (462665, 3735, [Z2, [0, []], [0, []]]),
    'hopf_protein_detached': (462105, 3735, LINK),
    'solomon_protein': (117797, 854, [Z2, [0, [2]], [0, [2, 2]]]),
    'solomon_protein_detached': (120717, 854, LINK),
    'roadmap_dragon_1000': (273516, 13724, [[0, []], [0, []]]),
    'roadmap_dragon_2000': (998360, 37893, [[0, []], [0, []]]),
    'roadmap_klein_bottle': (999863, 26207, [[1, []], [0, []]]),
    'roadmap_random': (386980, 19696, [[0, []], [0, []]]),
    'roadmap_vicsek': (835507, 7140, [[0, []], [0, []]]),
}


def load(name):
    path = os.path.join(RESULTS, f'{name}.json')
    if not os.path.exists(path):
        return None
    with open(path) as file:
        return json.load(file)['runs']


def counts(bars):
    """(number of bars, number of infinite bars)"""
    return len(bars), sum(1 for _, death in bars if death is None)


def deaths(bars):
    """{death (rounded, or 'inf'): number of bars}"""
    return dict(sorted(Counter('inf' if d is None else round(d, 2)
                               for _, d in bars).items(), key = str))


def multiset(bars):
    """[((birth, death), number of bars), ...]"""
    return sorted(Counter(tuple(bar) for bar in bars).items(), key = str)


def rank_torsion(layers, class_bound):
    """The layers (abelian invariants, trailing trivial ones left out) as
    [rank, torsion] for each layer 1, ..., class_bound."""
    layers = layers + [[]] * (class_bound - len(layers))
    return [[layer.count(0), [d for d in layer if d]] for layer in layers]


def molecule_bars(run, key):
    """The bars of a molecular run as a multiset: 'H1', 'H2' (persistent
    homology) or 'Q,k'."""
    bars = run['homology'][key[1]] if key[0] == 'H' else run['bars'][key]
    return Counter(tuple(bar) for bar in bars)


def checks():
    """(where, check, expected, obtained) for every check; obtained is None
    when its result is missing."""
    out = []

    def add(where, check, expected, obtained):
        out.append((where, check, expected, obtained))

    def run_of(experiment, name):
        runs = load(experiment)
        return runs and runs.get(name)

    def bars(name, key):
        run = run_of(name, name)
        return run and run['bars'][key]

    # the Rips filtrations: sizes, steps, h
    for name, (cells, levels, restarts, closures, unchanged, h) in STEPS.items():
        run = run_of(name, name)
        where = 'Sec. 6, point clouds' if name in ('X2', 'Y2') else 'new'
        expected = {'cells': cells, 'levels': levels, 'full': 1, 'restart': restarts,
                    'closure': closures, 'unchanged': unchanged, 'h': h}
        obtained = run and dict(
            cells = run['cells'], levels = run['levels'],
            **{kind: run['steps'].get(kind, 0)
               for kind in ('full', 'restart', 'closure', 'unchanged')},
            h = run['h'])
        add(where, f'{name}: cells, levels, steps, h', expected, obtained)
    for name, expected in FIRST_LEVEL.items():
        run = run_of(name, name)
        add('Sec. 6, App. E', f'{name}: generators and relators of the first level',
            list(expected), run and [run['generators_0'], run['relators_0']])

    # the Rips filtrations: barcodes over Q
    for name in ('X2', 'Y2'):
        b = bars(name, 'Q,1')
        add('Sec. 6, point clouds', f'{name}: infinite bars of lcq_1', 2,
            b and counts(b)[1])
    b = bars('X2', 'Q,2')
    add('Sec. 6, point clouds', 'X2: lcq_2 (bars, infinite), last death',
        [[136, 0], 57.78],
        b and [counts(b), max(round(d, 2) for _, d in b if d is not None)])
    b = bars('Y2', 'Q,2')
    add('Sec. 6, point clouds', 'Y2: lcq_2 (bars, infinite)', [94, 1], b and counts(b))
    for k, expected in ((1, {54.47: 1, 55.82: 1, 56.74: 1, 'inf': 2}),
                        (2, {54.47: 4, 55.82: 3, 56.74: 2, 57.78: 1}),
                        (3, {54.47: 20, 55.82: 12, 56.74: 6, 57.78: 2})):
        b = bars('X3', f'Q,{k}')
        add('new', f'X3: lcq_{k}, deaths', expected, b and deaths(b))
    for k, expected in ((1, (4, 2)), (2, (6, 1)), (3, (20, 2))):
        b = bars('Y3', f'Q,{k}')
        add('new', f'Y3: lcq_{k} (bars, infinite)', expected, b and counts(b))

    # the torsion experiment
    for name, fields in TORSION.items():
        for field, expected in fields.items():
            obtained = run_of(name, name) and [counts(bars(name, f'{field},{k}'))
                                               for k in (1, 2, 3)]
            add('new', f'{name}: lcq_1, lcq_2, lcq_3 over {field} (bars, infinite)',
                expected, obtained)

    # persistent homology
    for name, expected in HOMOLOGY.items():
        run = run_of('ph', name)
        add('new', f'PH {name}: infinite bars of H_1, H_2', expected,
            run and tuple(counts(run['homology'][dim])[1] for dim in ('1', '2')))
    run = run_of('ph', 'X2,F46337')
    homology = run and run['homology']
    add('new', 'PH X2: births of the infinite H_2 bars', [57.78], homology and [
        round(b, 2) for b, d in homology['2'] if d is None])
    add('new', 'PH X2: H_1 bars that end at 57.78', 0, homology and sum(
        1 for _, d in homology['1'] if d is not None and round(d, 2) == 57.78))

    # the hand-made filtrations
    for name, layers in HANDMADE.items():
        run = run_of('handmade', name)
        for k, expected in layers.items():
            add('App. E, by hand', f'{name}: lcq_{k} over Q', multiset(expected),
                run and multiset(run['bars'][f'Q,{k}']))

    # the links
    for name, ranks in LINK_LAYERS.items():
        run = run_of('links', f'{name},5')
        add('Sec. 6, links; Ex. 18', f'{name}: ranks of the layers 1-5 at level 0',
            ranks, run and [layer.count(0) for layer in run['layers_first']])
        for k, expected in LINK_BARS[name].items():
            for class_bound in (3, 5):
                run = run_of('links', f'{name},{class_bound}')
                add('Sec. 6, links', f'{name}: lcq_{k} over Q (class {class_bound})',
                    expected, run and multiset(run['bars'][f'Q,{k}']))

    # the molecules: interlocked against pulled apart. The same persistent
    # homology and lcq_1, bar for bar (in radii); then lcq_3 (Borromean
    # rings) or lcq_2 (catenane) tells them apart.
    for name, levels in MOLECULE_LEVELS.items():
        run = run_of('molecules', name)
        add('Sec. 6, molecules', f'{name}: levels', levels, run and run['levels'])
    for name, keys in MOLECULE_COUNTS.items():
        run = run_of('molecules', name)
        where = 'new' if 'catenane' in name else 'Sec. 6, molecules'
        for key, expected in keys.items():
            add(where, f'{name}: lcq_{key[2]} over Q (bars, infinite)', expected,
                run and counts(run['bars'][key]))
    for linked, apart, same, different in MOLECULE_PAIRS:
        a, b = run_of('molecules', linked), run_of('molecules', apart)
        where = 'new' if 'catenane' in linked else 'Sec. 6, molecules'
        obtained = a and b and {key: molecule_bars(a, key) == molecule_bars(b, key)
                                for key in same + different}
        add(where, f'{linked} against {apart}: equal barcodes',
            {**{key: True for key in same}, **{key: False for key in different}},
            obtained)

    # GAP's nq (gap_baseline.py): the layers of every level where critical
    # cells enter, and the barcodes over Q, F_2 and F_3
    names = (list(STEPS) + list(HANDMADE)
             + [f'{link},{c}' for link in LINK_LAYERS for c in (3, 5)] + MOLECULES)
    for name in dict.fromkeys(names):
        run = run_of('gap', name)
        add('Sec. 6, App. E', f"{name}: the layers and barcodes of GAP's nq",
            [True, True],
            run and [run['same_layers'], all(run['same_barcodes'].values())])

    # the bigger examples
    for name, (cells, levels, layers) in BIGGER.items():
        run = run_of('bigger', name)
        add('notes', f'{name}: cells, levels, layers at the last level',
            [cells, levels, layers],
            run and [run['cells'], run['levels'],
                     rank_torsion(run['layers_last'], run['class'])])
    return out


def main():
    rows = checks()
    lines = ['| where | check | expected | obtained | |',
             '| --- | --- | --- | --- | --- |']
    failed = 0
    for where, check, expected, obtained in rows:
        if obtained is None:
            verdict = 'MISSING'
        else:
            # JSON turns tuples into lists
            verdict = 'PASS' if json.loads(json.dumps(obtained)) == \
                json.loads(json.dumps(expected)) else 'FAIL'
        failed += verdict != 'PASS'
        print(f'{verdict:7} [{where}] {check}: expected {expected}, '
              f'obtained {obtained}')
        lines.append(f'| {where} | {check} | {expected} | {obtained} | {verdict} |')
    with open(os.path.join(RESULTS, 'checks.md'), 'w') as file:
        file.write('\n'.join(lines) + '\n')
    print(f'\n{len(rows) - failed} of {len(rows)} checks passed')
    sys.exit(1 if failed else 0)


if __name__ == '__main__':
    main()
