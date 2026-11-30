"""
The experiments of the paper, one function each. From the repository root:

    python experiments/run_experiments.py NAME [NAME ...]

with NAME among the experiments below (or `all`, which runs them one after
the other). Each one writes experiments/results/NAME.json, with the machine
and the versions of the software it ran on. check_results.py compares the
results with the expected values, and make_tables.py makes the tables from
them. The code is that of this repository (src/), whatever version of
lcq_persistence is installed.

    X2, Y2, X3, Y3, torus, klein, rp2w
                  Vietoris-Rips filtrations of point clouds (RIPS below):
                  the 2-skeleton, one level per edge length from the first
                  scale to the last, everything shorter than the first
                  scale at level 0
    handmade      the hand-made CW filtrations of the torus and of
                  S^2 v S^1 v S^1 (examples.torus and examples.wedge), up to
                  class 3
    links         the complements of the unlink, of the chain of three rings
                  and of the Borromean rings, losing a component at each
                  level, up to classes 3 and 5
    molecules     the complement of the union of balls around the atoms of
                  the molecular Borromean rings and of a [2]catenane, and of
                  the same rings pulled apart, up to class 3, with its
                  persistent homology
    ph            persistent homology (GUDHI) of the Rips filtrations of
                  torus, klein, rp2w (over F_2 and F_3) and X2 (over F_p,
                  p = 46337, for a field of characteristic 0)
    bigger        the bigger examples of bigger_examples.py: molecular and
                  protein links, and the point clouds of a persistent
                  homology benchmark, with up to a million cells; one run
                  each, without the baseline
    environment   only the machine and the versions (also GAP's and nq's)

For every filtration (a "run") the result has: the numbers of cells and of
levels, the generators and relators of the first level and of all the
levels, the number of levels where critical cells enter, how many levels
were full nilpotent quotients, restarts, normal closures or unchanged
(PersistentLCS.steps), the largest number of pc generators of a quotient
system (h), the time of every stage, and the barcodes of the layers over
Q, F_2 and F_3: bars [birth, death] in scales (Rips edge lengths, radii
for the molecules, levels for the links), with death None for the bars
that are still alive at the last level. The layers at the first and the
last level are kept as abelian invariants (torsion, then a 0 for every
free generator), and at every level where the quotient changes as [rank,
torsion] pairs.

Every filtration runs REPEATS times (5, or --repeats=N on the command
line), each time on a freshly built complex: the times are the median of
the runs for every stage (all of them in "seconds_runs"), and the runs must
give the same steps and barcodes. The bigger examples run once.

The baseline ("from_scratch") is the nilpotent quotient algorithm of the
same implementation, run from scratch on the presentation of every level
where critical cells enter: the layers of those levels, without the maps
between them, so a lower bound for recomputing the barcodes level by level.
"""

import json
import os
import platform
import statistics
import subprocess
import sys
import time
from collections import Counter
from datetime import datetime, timezone

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, 'src')) # the code of this repository

import gudhi as gd
import numpy as np
import scipy

import lcq_persistence
from lcq_persistence import examples
from lcq_persistence.algorithms import morse_matching
from lcq_persistence.algorithms import persistent_fundamental_group as pi1
from lcq_persistence.algorithms.graded_smith_normal_form import (
    graded_barcode,
)
from lcq_persistence.algorithms.persistent_nilpotent_quotients import (
    clean_relators,
    layer,
    nilpotent_quotient,
    persistent_lcs,
)
from lcq_persistence.filtrations import alpha_complement_persistence

RESULTS = os.path.join(ROOT, 'experiments', 'results')
INF = float('inf')
REPEATS = 5
FIELDS = {'Q': 0, 'F2': 2, 'F3': 3}

# The Rips filtrations: name -> (example, its arguments, class). X and Y
# are the torus and S^2 v S^1 v S^1 of examples.torus_rips and
# examples.wedge_rips, from scale 45 (class 2) or 54 (class 3) to 66. The
# torus, the Klein bottle and S^1 v RP^2 go from 54 to 68; the torus and the
# Klein bottle have the same 400 pairs of angles.
RIPS = {
    'X2': (examples.torus_rips, {}, 2),
    'Y2': (examples.wedge_rips, {}, 2),
    'X3': (examples.torus_rips, {'min_scale': 54}, 3),
    'Y3': (examples.wedge_rips, {'min_scale': 54}, 3),
    'torus': (examples.torus_rips, {'n_points': 400, 'min_scale': 54,
                                    'max_scale': 68}, 3),
    'klein': (examples.klein_bottle_rips, {}, 3),
    'rp2w': (examples.rp2_wedge_rips, {}, 3),
}

HANDMADE = ['torus', 'wedge']
LINKS = ['unlink_complement', 'hopf_chain_complement', 'borromean_complement']
LINK_CLASSES = (3, 5)

# The molecular examples, with their largest and smallest radius
MOLECULES = {
    'borromean_molecule': (1.62, 1.47),
    'detached_rings': (1.62, 1.47),
    'catenane_molecule': (1.75, 1.47),
    'detached_catenane': (1.75, 1.47),
}

# Persistent homology: name -> (fields, largest scale). GUDHI only has the
# fields F_p: X2 uses the largest prime it takes, for characteristic 0.
PH = {
    'torus': ((2, 3), 68),
    'klein': ((2, 3), 68),
    'rp2w': ((2, 3), 68),
    'X2': ((46337,), 66),
}


# ---------------------------------------------------------------------
# The machine and the versions
# ---------------------------------------------------------------------

def environment(gap = False):
    """The machine, the versions of Python and of the packages, and the
    commit of this repository. With gap = True, also the versions of GAP
    and of its nq package, if GAP is installed."""
    env = {
        'cpu': _cpu(),
        'cores': os.cpu_count(),
        'memory_gb': _memory_gb(),
        'os': _os(),
        'python': platform.python_version(),
        'lcq_persistence': lcq_persistence.__version__,
        'numpy': np.__version__,
        'scipy': scipy.__version__,
        'gudhi': gd.__version__,
        'commit': _git('describe', '--always', '--dirty', '--abbrev=12'),
    }
    if gap:
        env['gap'], env['nq'] = _gap_versions()
    return env


def _cpu():
    try:
        with open('/proc/cpuinfo') as cpuinfo:
            for line in cpuinfo:
                if line.startswith('model name'):
                    return line.split(':', 1)[1].strip()
    except OSError:
        pass
    return platform.processor() or platform.machine()


def _memory_gb():
    try:
        size = os.sysconf('SC_PAGE_SIZE') * os.sysconf('SC_PHYS_PAGES')
        return round(size / 2**30, 1)
    except (ValueError, OSError, AttributeError):
        return None


def _os():
    name = platform.platform()
    try:
        with open('/etc/os-release') as release:
            for line in release:
                if line.startswith('PRETTY_NAME='):
                    return f"{line.split('=', 1)[1].strip().strip(chr(34))} ({name})"
    except OSError:
        pass
    return name


def _git(*args):
    try:
        return subprocess.run(['git', '-C', ROOT, *args], capture_output = True,
                              text = True, check = True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return None


def _gap_versions():
    script = ('Print(GAPInfo.Version, "\\n"); '
              'if LoadPackage("nq") = true then '
              'Print(GAPInfo.PackagesLoaded.nq[2], "\\n"); fi; QUIT;')
    try:
        out = subprocess.run(['gap', '-q'], input = script, capture_output = True,
                             text = True, timeout = 120, check = True).stdout.split()
    except (OSError, subprocess.TimeoutExpired, subprocess.CalledProcessError):
        return None, None
    return (out + [None, None])[0], (out[1:] + [None])[0]


# ---------------------------------------------------------------------
# One filtration through the pipeline
# ---------------------------------------------------------------------

def lcq_run(X, class_bound, baseline = True):
    """
    The record of one filtered complex X (see the module docstring): the
    pipeline stage by stage, with the steps of the incremental sweep, the
    barcodes of the layers 1, ..., class_bound over Q, F_2 and F_3, and
    the baseline from scratch.
    """
    out = {
        'cells': sum(map(len, X.cells_lists)),
        'levels': X.filtration_levels + 1,
        'class': class_bound,
    }
    if X.scales is not None:
        out['first_scale'] = float(X.scales[0])
        out['last_scale'] = float(X.scales[-1])
    if X.points is not None:
        out['points'] = len(X.points)
    seconds = {}

    start = time.perf_counter()
    morse_matching.generate_matching(X, same_level = True)
    seconds['matching'] = time.perf_counter() - start

    start = time.perf_counter()
    generators, relators = pi1.nested_filtrated_presentations(X)
    seconds['pi1'] = time.perf_counter() - start
    out.update(
        generators_0 = len(generators[0]), relators_0 = len(relators[0]),
        generators = sum(map(len, generators)), relators = sum(map(len, relators)),
        critical_levels = sum(1 for g, r in zip(generators, relators) if g or r),
    )

    start = time.perf_counter()
    result = persistent_lcs(generators, relators, class_bound)
    seconds['update'] = time.perf_counter() - start
    out['steps'] = dict(Counter(result.steps))
    out['step_seconds'] = {
        kind: sum(t for k, t in zip(result.steps, result.timings) if k == kind)
        for kind in out['steps']
    }
    # every pc generator of a class-c quotient system is in one of the
    # layers 1, ..., c
    out['h'] = max(sum(len(layers[k].generators) for k in layers)
                   for layers in result.layers)
    # the levels where the quotient changes, with the rank and the torsion
    # of its layers there
    out['changes'] = [
        {'level': t, 'scale': _scale(X, t), 'step': kind,
         'layers': [[layer.count(0), [d for d in layer if d]]
                    for layer in result.lower_central_factors(t)]}
        for t, kind in enumerate(result.steps) if kind != 'unchanged'
    ]
    out['layers_first'] = result.lower_central_factors(0)
    out['layers_last'] = result.lower_central_factors(len(result.steps) - 1)

    # barcodes: degree d of the module is level d - 1
    bars = {}
    for field, p in FIELDS.items():
        start = time.perf_counter()
        for k in range(1, class_bound + 1):
            rows, cols, columns, _, _ = result.graded_presentation(
                k, sparse = True, p = p)
            bars[f'{field},{k}'] = [
                [_scale(X, birth - 1), None if death == INF else _scale(X, death - 1)]
                for birth, death in graded_barcode(rows, cols, columns, p = p)
            ]
        seconds[f'barcodes_{field}'] = time.perf_counter() - start
    out['bars'] = bars

    if baseline:
        seconds['from_scratch'] = from_scratch(generators, relators, class_bound)
    out['seconds'] = seconds
    return out


def _scale(X, level):
    # the scale of a level (0, 1, ...): its edge length or radius, or the
    # level itself when X has no scales
    return level if X.scales is None else float(X.scales[level])


def from_scratch(generators, relators, class_bound):
    """Seconds of the baseline: Nickel's algorithm of this implementation
    (nilpotent_quotient) from scratch on the presentation of every level
    where critical cells enter, and its layers 1, ..., class_bound."""
    ids, letters, words = {}, [], []
    start = time.perf_counter()
    for gens, rels in zip(generators, relators):
        for x in gens:
            ids[x] = len(letters)
            letters.append(ids[x])
        words += clean_relators([[(ids[x], int(e)) for x, e in r] for r in rels])
        if gens or rels:
            qs = nilpotent_quotient(list(letters), list(words), class_bound)
            for k in range(1, class_bound + 1):
                layer(qs, k)
    return time.perf_counter() - start


def _timed(build):
    start = time.perf_counter()
    X = build()
    return X, time.perf_counter() - start


def repeated_run(build, class_bound, after = None, repeats = None,
                 baseline = True):
    """
    lcq_run on a fresh complex build(), repeats times (REPEATS by default),
    with the time to build it ('complex') and after(X, record), if given,
    for more timed stages. Returns the record of the first run with the
    median time of every stage (all the times in record['seconds_runs']),
    and its complex. Raises AssertionError if two runs give different steps
    or barcodes.
    """
    records = []
    for _ in range(repeats or REPEATS):
        X, seconds = _timed(build)
        record = lcq_run(X, class_bound, baseline = baseline)
        record['seconds'] = {'complex': seconds, **record['seconds']}
        if after is not None:
            after(X, record)
        if records and (record['steps'] != records[0]['steps']
                        or record['bars'] != records[0]['bars']):
            raise AssertionError('two runs of the same filtration differ')
        records.append(record)
        if records[0] is record:
            first_X = X
    first = records[0]
    first['seconds_runs'] = [record['seconds'] for record in records]
    first['seconds'] = {key: statistics.median(record['seconds'][key]
                                               for record in records)
                        for key in first['seconds']}
    return first, first_X


# ---------------------------------------------------------------------
# The experiments
# ---------------------------------------------------------------------

def rips(name):
    """One Rips filtration of RIPS, through the pipeline."""
    make, arguments, class_bound = RIPS[name]
    run, _ = repeated_run(lambda: make(**arguments), class_bound)
    run['example'] = f'examples.{make.__name__}({_arguments(arguments)})'
    return {name: run}


def handmade():
    """The hand-made CW filtrations of the torus and of S^2 v S^1 v S^1, up
    to class 3."""
    runs = {}
    for name in HANDMADE:
        run, _ = repeated_run(getattr(examples, name), 3)
        run['example'] = f'examples.{name}()'
        runs[f'handmade_{name}'] = run # torus is also a Rips filtration
    return runs


def links():
    """The link complements, up to classes 3 and 5."""
    runs = {}
    for name in LINKS:
        for class_bound in LINK_CLASSES:
            run, _ = repeated_run(getattr(examples, name), class_bound)
            run['example'] = f'examples.{name}()'
            runs[f'{name},{class_bound}'] = run
    return runs


def molecules():
    """The molecular rings, up to class 3, with the persistent homology of
    the complement (through Alexander duality, by GUDHI)."""
    runs = {}
    for name, (max_radius, min_radius) in MOLECULES.items():
        def homology(X, record, max_radius = max_radius, min_radius = min_radius):
            start = time.perf_counter()
            record['persistence'] = alpha_complement_persistence(
                X.points, max_radius = max_radius, min_radius = min_radius,
                n_levels = None)
            record['seconds']['gudhi'] = time.perf_counter() - start

        run, X = repeated_run(getattr(examples, name), 3, homology)
        run['example'] = f'examples.{name}()'
        persistence = run.pop('persistence')
        run['homology'] = {
            str(dim): _sorted_bars(
                [_scale(X, int(birth)),
                 None if death == INF else _scale(X, int(death))]
                for d, (birth, death) in persistence if d == dim)
            for dim in (0, 1, 2)
        }
        runs[name] = run
    return runs


def ph():
    """Persistent homology of the Rips filtrations of PH (from scale 0, up
    to dimension 3, so that H_2 is right), with GUDHI."""
    runs = {}
    for name, (fields, max_scale) in PH.items():
        make, arguments, _ = RIPS[name]
        points = make(**arguments).points
        for p in fields:
            start = time.perf_counter()
            st = gd.RipsComplex(points = points, max_edge_length = max_scale) \
                .create_simplex_tree(max_dimension = 3)
            st.compute_persistence(homology_coeff_field = p)
            seconds = time.perf_counter() - start
            homology = {
                str(dim): _sorted_bars(
                    [float(b), None if d == INF else float(d)]
                    for b, d in st.persistence_intervals_in_dimension(dim))
                for dim in (0, 1, 2)
            }
            runs[f'{name},F{p}'] = {
                'points': len(points), 'simplices': st.num_simplices(),
                'last_scale': max_scale, 'field': p, 'seconds': seconds,
                'homology': homology,
            }
    return runs


def bigger():
    """The bigger examples of bigger_examples.py, once each and without the
    baseline (from scratch at their thousands of levels, with up to 40
    generators, it would take hours), with the time of persistent homology
    of the same filtration with GUDHI."""
    import bigger_examples

    runs = {}
    for name, (build, class_bound, data) in bigger_examples.BIGGER.items():
        print(f'   {name}', flush = True)
        run, _ = repeated_run(build, class_bound, _gudhi_time, repeats = 1,
                              baseline = False)
        run['data'] = data
        runs[name] = run
    return runs


def _gudhi_time(X, record):
    # Persistent homology of the filtration of X with GUDHI, construction
    # included: of the complement of the balls (by Alexander duality, as
    # molecules) when X has radii, of the Rips 2-skeleton up to the last
    # scale otherwise.
    start = time.perf_counter()
    if getattr(X, 'radii', None):
        alpha_complement_persistence(X.points, max_radius = X.radii[0],
                                     min_radius = X.radii[1], n_levels = None)
    else:
        gd.RipsComplex(points = X.points, max_edge_length = X.scales[-1]) \
            .create_simplex_tree(max_dimension = 2).compute_persistence()
    record['seconds']['gudhi'] = time.perf_counter() - start


def _sorted_bars(bars):
    # bars [birth, death] by birth, then death, None (infinite) last
    return sorted(bars, key = lambda bar: (bar[0], INF if bar[1] is None else bar[1]))


def _arguments(arguments):
    return ', '.join(f'{key} = {value!r}' for key, value in arguments.items())


EXPERIMENTS = {
    **{name: (lambda name = name: rips(name)) for name in RIPS},
    'handmade': handmade,
    'links': links,
    'molecules': molecules,
    'ph': ph,
    'bigger': bigger,
    'environment': dict,
}


def main(names):
    global REPEATS
    for option in [name for name in names if name.startswith('--repeats=')]:
        REPEATS = int(option.split('=', 1)[1])
        names.remove(option)
    unknown = [name for name in names if name not in EXPERIMENTS and name != 'all']
    if not names or unknown:
        sys.exit(f'usage: run_experiments.py NAME [NAME ...], NAME in '
                 f'{", ".join(EXPERIMENTS)} or all (unknown: {", ".join(unknown)})')
    if 'all' in names:
        names = list(EXPERIMENTS)
    os.makedirs(RESULTS, exist_ok = True)
    for name in names:
        print(f'{name} ...', flush = True)
        start = time.perf_counter()
        runs = EXPERIMENTS[name]()
        result = {
            'experiment': name,
            'date': datetime.now(timezone.utc).isoformat(timespec = 'seconds'),
            'environment': environment(gap = name == 'environment'),
            'repeats': REPEATS,
            'seconds': time.perf_counter() - start,
            'runs': runs,
        }
        path = os.path.join(RESULTS, f'{name}.json')
        with open(path, 'w') as file:
            json.dump(result, file, indent = 1)
        print(f'{name}: {result["seconds"]:.1f} s, written to {path}')
        for run, record in runs.items():
            print('   ', run, _summary(record), flush = True)


def _summary(record):
    # one line per run: steps, h, the main times and the numbers of bars
    # (all of them, infinite ones) of every field and layer
    keys = ('cells', 'levels', 'steps', 'h', 'simplices')
    parts = [f'{key} {record[key]}' for key in keys if key in record]
    if isinstance(record.get('seconds'), dict):
        parts.append('s ' + ' '.join(f'{key} {value:.2f}'
                                      for key, value in record['seconds'].items()))
    for key, bars in record.get('bars', {}).items():
        parts.append(f'{key}: ({len(bars)}, {sum(1 for _, d in bars if d is None)})')
    for dim, bars in record.get('homology', {}).items():
        parts.append(f'H{dim}: ({len(bars)}, {sum(1 for _, d in bars if d is None)})')
    return ', '.join(parts)


if __name__ == '__main__':
    main(sys.argv[1:])
