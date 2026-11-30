"""
GAP's nq on the filtrations of run_experiments.py: a baseline, and a check
of their layers and barcodes. Needs Sage, with the GAP packages nq and
polycyclic (see tests/gap/README.md). From the repository root:

    python experiments/gap_baseline.py [NAME ...]

with NAME among the Rips filtrations of run_experiments.py, handmade, links
and molecules (by default all of them). It writes
experiments/results/gap.json.

The baseline. One GAP session per filtration runs nq (LowerCentralFactors,
up to the class of the filtration) from scratch at every level where
critical cells enter, on the presentation of that level. To be fair to
GAP, the presentation is the one lcq-persistence works with: the
generators of the nested presentations, and their relators freely and
cyclically reduced, without the trivial and repeated ones (the 50,000 to
80,000 relators of a Rips filtration are mostly trivial: a few hundred are
left). The loop runs inside GAP and is timed by GAP's clock, with the time
to build the presentations (the free group, the words and the fp group)
apart from the time inside nq. The levels where the presentation does not
change (no new generator, no new relator after the cleaning) could be
skipped too: their times are also given apart ("changed").

The check. The layers of every one of these levels, as nq computes them,
against those of lcq-persistence; and the barcodes over Q, F_2 and F_3 of
GAP's layer maps (looping_lcs_persistence.g) against those of
lcq-persistence. For the barcodes, GAP's maps are computed between the
levels where GAP's layers change or new generators enter, and the first
one: at any other level, the map from the level before is onto (the same
generators, more relators) between groups with the same invariants, so an
isomorphism, which leaves the barcode as it is.
"""

import json
import os
import sys
import time
from datetime import datetime, timezone

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, '..', 'tests', 'gap'),
                os.path.join(HERE, '..', 'tests')]
# run_experiments puts src/ on the path, before lcq_persistence is imported
import looping_reference as ref
import run_experiments as rx
from sage.all import libgap
from test_against_gap import gap_barcode, gap_layer_modules, invariant_factors

from lcq_persistence import examples
from lcq_persistence.algorithms import morse_matching
from lcq_persistence.algorithms import persistent_fundamental_group as pi1
from lcq_persistence.algorithms.persistent_nilpotent_quotients import (
    clean_relators,
    persistent_lcs,
)

INF = float('inf')

ref.load_gap_code()
# levels: a list of [n, words], one per level: n the number of generators
# of the level, words its new relators as LetterRep lists (i or -i for the
# generator i or its inverse). Returns [LowerCentralFactors(G, c), build
# time, nq time] for each level, times in nanoseconds. nq stops with an
# error on groups with at most one generator: their only layer is G^ab, so
# for them the first entry is AbelianInvariants(G) instead, marked by a
# fourth entry true.
libgap.eval('''LCQBaselineLoop := function(levels, c)
    local F, fam, rels, out, level, t0, t1, t2, G, factors;
    F := fail;
    rels := [];
    out := [];
    for level in levels do
        t0 := NanosecondsSinceEpoch();
        if F = fail or level[1] <> Length(GeneratorsOfGroup(F)) then
            F := FreeGroup(level[1]);
            fam := FamilyObj(One(F));
            rels := List(rels, r -> AssocWordByLetterRep(fam, LetterRepAssocWord(r)));
        fi;
        Append(rels, List(level[2], r -> AssocWordByLetterRep(fam, r)));
        G := F / rels;
        t1 := NanosecondsSinceEpoch();
        if level[1] <= 1 then
            factors := AbelianInvariants(G);
        else
            factors := LowerCentralFactors(G, c);
        fi;
        t2 := NanosecondsSinceEpoch();
        Add(out, [factors, t1 - t0, t2 - t1, level[1] <= 1]);
    od;
    return out;
end''')


def complexes(name):
    """(run, complex, class) of an experiment of run_experiments.py."""
    if name in rx.RIPS:
        make, arguments, class_bound = rx.RIPS[name]
        return [(name, make(**arguments), class_bound)]
    if name == 'handmade':
        return [(f'handmade_{example}', getattr(examples, example)(), 3)
                for example in rx.HANDMADE]
    if name == 'links':
        return [(f'{link},{c}', getattr(examples, link)(), c)
                for link in rx.LINKS for c in rx.LINK_CLASSES]
    if name == 'molecules':
        return [(molecule, getattr(examples, molecule)(), 3)
                for molecule in rx.MOLECULES]
    raise ValueError(f'unknown experiment {name}')


def letter_rep(word):
    # a word [(letter, exponent), ...] in letters 0, 1, ... as a LetterRep
    rep = []
    for x, e in word:
        rep += [(x + 1) if e > 0 else -(x + 1)] * abs(e)
    return rep


def compare(X, class_bound):
    morse_matching.generate_matching(X, same_level = True)
    generators, relators = pi1.nested_filtrated_presentations(X)
    ours = persistent_lcs(generators, relators, class_bound)

    # the cleaned presentation of every level, as new generators and new
    # (distinct, nontrivial) relators
    ids, seen = {}, set()
    new_words, levels, critical = [], [], []
    for t, (gens, rels) in enumerate(zip(generators, relators)):
        for x in gens:
            ids[x] = len(ids)
        words = []
        for w in clean_relators([[(ids[x], int(e)) for x, e in r] for r in rels]):
            if tuple(w) not in seen:
                seen.add(tuple(w))
                words.append(w)
        new_words.append(words)
        if gens or rels:
            critical.append(t)
            levels.append([len(ids), [letter_rep(w) for w in words]])

    start = time.perf_counter()
    out = libgap.LCQBaselineLoop(levels, class_bound)
    loop = time.perf_counter() - start
    factors = []
    for entry in out:
        if entry[3].sage(): # at most one generator: G^ab, as invariant factors
            ab = invariant_factors([int(v) for v in entry[0]])
            factors.append([ab] if ab else [])
        else:
            factors.append([[int(v) for v in layer] for layer in entry[0]])
    build = [int(entry[1]) / 1e9 for entry in out]
    nq = [int(entry[2]) / 1e9 for entry in out]
    changed = [i for i, t in enumerate(critical) if generators[t] or new_words[t]]

    record = {
        'levels': len(generators),
        'nq_calls': len(critical),
        'seconds_build': sum(build),
        'seconds_nq': sum(nq),
        'seconds_loop': loop,
        'changed_levels': len(changed),
        'seconds_build_changed': sum(build[i] for i in changed),
        'seconds_nq_changed': sum(nq[i] for i in changed),
    }
    mismatches = [t for t, f in zip(critical, factors)
                  if f != ours.lower_central_factors(t)]
    record['same_layers'] = not mismatches
    record['layer_mismatches'] = mismatches[:10]

    # GAP's barcodes, from its maps between the levels where its layers
    # change or generators enter
    kept = [critical[0]] + [
        t for i, t in enumerate(critical[1:], 1)
        if generators[t] or factors[i] != factors[i - 1]
    ]
    compressed_gens, compressed_rels, previous = [], [], -1
    for t in kept:
        compressed_gens.append([x for s in range(previous + 1, t + 1)
                                for x in generators[s]])
        compressed_rels.append([w for s in range(previous + 1, t + 1)
                                for w in new_words[s]])
        previous = t
    names = {i: x for x, i in ids.items()}
    compressed_rels = [[[(names[x], e) for x, e in w] for w in rels]
                       for rels in compressed_rels]
    start = time.perf_counter()
    modules = gap_layer_modules(compressed_gens, compressed_rels, class_bound)
    record['seconds_maps'] = time.perf_counter() - start
    record['kept_levels'] = len(kept)
    level = lambda degree: degree if degree == INF else kept[degree - 1] + 1
    same = {}
    for field, p in rx.FIELDS.items():
        for k in range(1, class_bound + 1):
            gap_bars = sorted((level(b), level(d))
                              for b, d in gap_barcode(modules, k, p))
            same[f'{field},{k}'] = gap_bars == ours.barcode(k, p)
    record['same_barcodes'] = same
    return record


def main(names):
    names = names or list(rx.RIPS) + ['handmade', 'links', 'molecules']
    path = os.path.join(rx.RESULTS, 'gap.json')
    result = {'experiment': 'gap', 'runs': {}}
    if os.path.exists(path):
        with open(path) as file:
            result = json.load(file)
    for name in names:
        for run, X, class_bound in complexes(name):
            record = compare(X, class_bound)
            result['runs'][run] = record
            print(run, {key: value for key, value in record.items()
                        if key != 'same_barcodes'},
                  'barcodes', all(record['same_barcodes'].values()), flush = True)
        result['date'] = datetime.now(timezone.utc).isoformat(timespec = 'seconds')
        result['environment'] = rx.environment(gap = True)
        with open(path, 'w') as file:
            json.dump(result, file, indent = 1)


if __name__ == '__main__':
    main(sys.argv[1:])
