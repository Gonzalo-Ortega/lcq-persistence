"""
Checks lcq_persistence against GAP: GAP's nilpotent quotient program nq
(with polycyclic) is the oracle for the persistent nilpotent quotients, and
the looping pipeline of looping_reference.py for the whole pipeline. Needs
Sage, with the GAP packages nq and polycyclic (and HAP for the last test,
which is skipped without it).

  1. The worked examples A, B and C of tests/: their layers at every level
     (GAP's LowerCentralFactors) and their barcodes over Q, F_2 and F_3
     (from the layer maps of looping_lcs_persistence.g), and the same
     barcodes for the two-level filtrations of tests/ (Heisenberg, torus,
     Klein bottle, Z * Z/2); and the HNF and Smith normal form against
     Sage.
  2. The random presentations and nested filtrations of tests/: the same
     layers and barcodes as GAP's.
  3. The complexes of tests/test_pipeline.py: the pure Python Morse
     matching makes the same pairs as the original one (with Sage's
     DiGraph), the nested presentations present the same groups as the
     default ones, and the barcodes of layers 1, 2 and 3 are the looping
     pipeline's (and those stored in tests/test_pipeline.py).
  4. The link presentations stored in lcq_persistence.examples are HAP's.

Run with  python3 tests/gap/test_against_gap.py [--quick]  (--quick runs
fewer random cases and skips the slowest layers), or with pytest.
"""

import os
import random
import sys
import time
import traceback
import unittest

import looping_reference as ref
from sage.all import ZZ, libgap, matrix

from lcq_persistence import examples
from lcq_persistence.algorithms.persistent_nilpotent_quotients import (
    HermiteNormalForm,
    clean_relators,
    compressed_restart,
    nilpotent_quotient,
    persistent_lcs,
    smith_form,
)

# The worked examples, random filtrations and complexes of tests/.
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from test_persistent_nilpotent_quotients import (
    EXAMPLE_A,
    EXAMPLE_B,
    EXAMPLE_C,
    LAYERS_A,
    LAYERS_B,
    LAYERS_C,
    SMALL_FILTRATIONS,
    check_quotient,
    comm,
    concat,
    layer_factors,
    module_barcode,
    own_module,
    random_filtration,
    random_relator,
    small_barcodes,
)
from test_pipeline import EXPECTED, bar_counts, pipeline_complexes

QUICK = '--quick' in sys.argv

ref.load_gap_code()
# Relation matrix of a layer of LCSNilpotentQuotientData: one row per
# generator of finite relative order, ro * e_j - exponents of its power.
libgap.eval('''LCSLayerRelations := function(data, i)
    local pcp, ro, rels, j, row;
    pcp := data.pcps[i];
    ro := RelativeOrdersOfPcp(pcp);
    rels := [];
    for j in [1 .. Length(pcp)] do
        if ro[j] > 0 then
            row := -ExponentsByPcp(pcp, pcp[j]^ro[j]);
            row[j] := row[j] + ro[j];
            Add(rels, row);
        fi;
    od;
    return rels;
end''')


def skip(reason):
    # pytest's skip under pytest; otherwise unittest.SkipTest, which main()
    # reports
    if 'pytest' in sys.modules:
        import pytest
        pytest.skip(reason)
    raise unittest.SkipTest(reason)


# ---------------------------------------------------------------------
# GAP oracle
# ---------------------------------------------------------------------

def invariant_factors(elementary):
    """Invariant factors (GAP's LowerCentralFactors style) from a list of
    elementary divisors and zeros (GAP's AbelianInvariants style)."""
    free = elementary.count(0)
    by_prime = {}
    for q in elementary:
        if q > 1:
            p = min(d for d in range(2, q + 1) if q % d == 0)
            by_prime.setdefault(p, []).append(q)
    torsion = []
    for powers in by_prime.values():
        for i, q in enumerate(sorted(powers, reverse=True)):
            if i == len(torsion):
                torsion.append(1)
            torsion[i] *= q
    return sorted(torsion) + [0] * free


def gap_length(obj):
    return int(libgap.Length(obj))


def gap_lower_central_factors(G, C):
    """LowerCentralFactors(G, C), also for G with at most one generator (nq
    stops with an error on those; their only nontrivial layer is G^ab)."""
    n = gap_length(libgap.GeneratorsOfGroup(G))
    if n == 0:
        return []
    if n == 1:
        ab = invariant_factors([int(v) for v in libgap.AbelianInvariants(G)])
        return [ab] if ab else []
    return [[int(v) for v in layer] for layer in libgap.LowerCentralFactors(G, C)]


def gap_layer_modules(generators, relators, C):
    """
    The layers of a nested filtration as computed by looping_lcs_persistence.g
    (GAP's nq and polycyclic): for each level t and layer k, the number of
    pcp generators, the relation rows and the matrix of the map to level
    t+1 (rows: source generators), as plain Python lists.
    """
    letters, rels, datas, groups = [], [], [], []
    for gens, new_rels in zip(generators, relators):
        letters += gens
        rels += new_rels
        G = ref.gap_group(letters, rels)
        groups.append(G)
        datas.append(libgap.LCSNilpotentQuotientData(G, C))
    pcps = libgap.eval('data -> data.pcps')
    dims = [[gap_length(pcps(d)[k - 1]) for k in range(1, C + 1)] for d in datas]
    relations = [[[[int(v) for v in row] for row in libgap.LCSLayerRelations(d, k)]
                  for k in range(1, C + 1)] for d in datas]
    maps = []
    for t in range(len(datas) - 1):
        if all(d == 0 for d in dims[t]):
            # LCSInducedMaps fails ("cannot compute this") when the source
            # quotient is trivial but G_t has generators and the target is
            # not trivial; the maps have no rows anyway.
            maps.append([[] for _ in range(C)])
            continue
        target_gens = libgap.GeneratorsOfGroup(groups[t + 1])
        n_source = gap_length(libgap.GeneratorsOfGroup(groups[t]))
        images = [target_gens[i] for i in range(n_source)]
        induced = libgap.LCSInducedMaps(datas[t], images, datas[t + 1], C)
        maps.append([[[int(v) for v in row] for row in induced[k - 1]]
                     for k in range(1, C + 1)])
    return dims, relations, maps


def gap_barcode(gap_modules, k, p):
    dims, relations, maps = gap_modules
    return module_barcode([d[k - 1] for d in dims], [r[k - 1] for r in relations],
                          [m[k - 1] for m in maps], p)


# ---------------------------------------------------------------------
# 1. Worked examples
# ---------------------------------------------------------------------

def test_hnf_and_smith_form():
    rng = random.Random(0)
    for _ in range(200):
        nrows, ncols = rng.randint(0, 5), rng.randint(1, 5)
        rows = [[rng.randint(-6, 6) for _ in range(ncols)] for _ in range(nrows)]
        H = HermiteNormalForm()
        for row in rows:
            H.insert(dict(enumerate(row)))
        H.reduce_above()
        mine = [[H.rows[p].get(j, 0) for j in range(ncols)] for p in sorted(H.rows)]
        # Sage's echelon form over ZZ is the same row HNF (pivots > 0,
        # entries above pivots reduced into [0, pivot))
        A = matrix(ZZ, nrows, ncols, concat(rows))
        sage = [list(r) for r in A.echelon_form().rows() if any(r)]
        assert mine == sage, (rows, mine, sage)

        d, V, Vinv = smith_form(rows, ncols)
        MV, MVinv = matrix(ZZ, V), matrix(ZZ, Vinv)
        assert MV * MVinv == 1
        expected = list(A.elementary_divisors()) + [0] * (ncols - min(nrows, ncols))
        assert d == expected[:ncols], (rows, d, expected)
        # row space of A V is the row space of diag(d)
        D = matrix(ZZ, ncols, ncols, {(i, i): x for i, x in enumerate(d)})
        assert (A * MV).row_module() == D.row_module(), (rows, d)


def test_examples_match_gap():
    for (generators, relators), layers in ((EXAMPLE_A, LAYERS_A), (EXAMPLE_B, LAYERS_B),
                                           (EXAMPLE_C, LAYERS_C)):
        letters, rels = [], []
        for t, (gens, new_rels) in enumerate(zip(generators, relators)):
            letters += gens
            rels += new_rels
            G = ref.gap_group(letters, rels)
            assert gap_lower_central_factors(G, 3) == layers[t]


def test_examples_barcodes_match_gap():
    for example in (EXAMPLE_A, EXAMPLE_B, EXAMPLE_C):
        result = persistent_lcs(*example, 3)
        gap = gap_layer_modules(*example, 3)
        for k in (1, 2, 3):
            for p in (0, 2, 3):
                assert result.barcode(k, p) == gap_barcode(gap, k, p), (example, k, p)
                assert result.barcode(k, p) == module_barcode(*own_module(result, k), p)


def test_small_filtrations_match_gap():
    # The barcodes of the two-level filtrations, from GAP's layers and
    # maps, are the expected ones, and ours.
    for name, (filtration, _, _) in SMALL_FILTRATIONS.items():
        result = persistent_lcs(*filtration, 3)
        gap = gap_layer_modules(*filtration, 3)
        for p in (0, 2, 3):
            expected = small_barcodes(name, p)
            for k in (1, 2, 3):
                assert gap_barcode(gap, k, p) == expected[k] == \
                    result.barcode(k, p), (name, k, p)


# ---------------------------------------------------------------------
# 2. Random presentations and filtrations
# ---------------------------------------------------------------------

def test_random_presentations():
    rng = random.Random(10)
    for C in (2, 3, 4):
        for _ in range(40 if QUICK else 150):
            letters = [f'x{i}' for i in range(rng.randint(1, 4 if C < 4 else 3))]
            rels = [random_relator(rng, letters) for _ in range(rng.randint(0, 4))]
            result = persistent_lcs([letters], [rels], C, keep_quotients = True)
            expected = gap_lower_central_factors(ref.gap_group(letters, rels), C)
            assert result.lower_central_factors(0) == expected, (letters, rels, C)
            check_quotient(result, 0, rels)


def test_random_filtrations():
    rng = random.Random(11)
    for C in (2, 3):
        for case in range(25 if QUICK else 80):
            generators, relators = random_filtration(rng, 7)
            result = persistent_lcs(generators, relators, C, keep_quotients = True)
            letters, rels = [], []
            for t, (gens, new_rels) in enumerate(zip(generators, relators)):
                letters += gens
                rels += new_rels
                expected = gap_lower_central_factors(ref.gap_group(letters, rels), C)
                assert result.lower_central_factors(t) == expected, (
                    generators, relators, C, t, result.steps)
                check_quotient(result, t, rels)
            # barcodes against the maps of looping_lcs_persistence.g
            gap = gap_layer_modules(generators, relators, C) if case % 3 == 0 else None
            for k in range(1, C + 1):
                for p in (0, 2, 3):
                    if gap:
                        assert result.barcode(k, p) == gap_barcode(gap, k, p), (
                            generators, relators, C, k, p)


def test_restarts():
    # Filtrations with free generators midway: the compressed restart.
    rng = random.Random(12)
    restarts = 0
    for _ in range(15 if QUICK else 40):
        letters = ['x0', 'x1']
        generators = [list(letters), ['x2'], [], ['x3'], []]
        relators = [
            [random_relator(rng, letters)],
            [random_relator(rng, letters + ['x2'])],
            [random_relator(rng, letters + ['x2'])],
            [comm([('x3', 1)], [('x0', 1)]) * 2],
            [random_relator(rng, letters + ['x2', 'x3'])],
        ]
        gap = gap_layer_modules(generators, relators, 3)
        result = persistent_lcs(generators, relators, 3, keep_quotients = True)
        restarts += result.steps.count('restart')
        all_letters, rels = [], []
        for t in range(5):
            all_letters += generators[t]
            rels += relators[t]
            expected = gap_lower_central_factors(ref.gap_group(all_letters, rels), 3)
            assert result.lower_central_factors(t) == expected, t
            check_quotient(result, t, rels)
        for k in (1, 2, 3):
            for p in (0, 2):
                assert result.barcode(k, p) == gap_barcode(gap, k, p), (k, p)
    assert restarts > 0


def test_free_generators():
    # A level with free new generators and no relators: the compressed
    # restart against GAP (nq_C of Q * F), for random Q (with torsion, or
    # trivial) and one or two free letters, classes 1 to 4.
    rng = random.Random(13)
    for C in (1, 2, 3, 4):
        for _ in range(8 if QUICK else 25):
            letters = [f'x{i}' for i in range(rng.randint(0, 3))]
            rels = []
            if letters:
                rels = clean_relators([random_relator(rng, letters)
                                       for _ in range(rng.randint(0, 3))])
            free = [f'z{i}' for i in range(rng.randint(1, 2))]
            qs = nilpotent_quotient(letters, rels, C)
            restart = compressed_restart(qs, free, [], C)
            expected = gap_lower_central_factors(ref.gap_group(letters + free, rels), C)
            assert layer_factors(restart, C) == expected, (letters, rels, free, C)


# ---------------------------------------------------------------------
# 3. The complete pipeline
# ---------------------------------------------------------------------

# The largest layer of the looping pipeline, where it is slow (the nq loop
# takes 13 s and 70 s on layer 3 of the big torus) or does not finish
# (layer 2 of the torus grid Rips filtration: level 0 is free of rank 49).
LOOPING_MAX_LAYER = {
    'big torus': 2 if QUICK else 3,
    'simplicial RP2': 2 if QUICK else 3,
    'torus grid Rips': 1,
}


def matching(X):
    """The pairs of a matching, and the level sets it fills, by cell count."""
    pairs = sorted((c.dim, c.count, c.matched.dim, c.matched.count)
                   for cells in X.cells_lists for c in cells if c.matched is not None)
    sets = [[sorted(c.count for c in level) for level in family] for family in (
        X.filtration_unmatched_1_cells, X.filtration_unmatched_2_cells,
        X.filtration_matched_1_cells_with_0_cells,
        X.filtration_matched_1_cells_with_2_cells)]
    return pairs, sets


def test_matchings_match_digraph():
    # The pure Python matching checks the acyclicity of each new pair
    # locally; the original one checked the whole modified Hasse diagram
    # with Sage's DiGraph. They make the same pairs.
    for name, (make, _, _) in pipeline_complexes().items():
        for same_level in (True, False):
            mine, original = make(), make()
            mine.generate_matching(same_level = same_level)
            ref.generate_matching(original, same_level = same_level)
            assert matching(mine) == matching(original), (name, same_level)


def test_nested_presentations():
    # The nested presentations present the same groups as the default
    # (cross-level) presentations of the original matching.
    for name, (make, _, _) in pipeline_complexes().items():
        old = make()
        ref.generate_matching(old)
        groups, _ = ref.filtrated_fundamental_group_with_images(old)

        new = make()
        new.generate_matching(same_level = True)
        generators, relators = new.nested_filtrated_presentations()
        C = 2 if len(groups[0].gens()) < 20 else 1
        letters, rels = [], []
        for t, (gens, new_rels) in enumerate(zip(generators, relators)):
            letters += gens
            rels += new_rels
            mine = gap_lower_central_factors(ref.gap_group(letters, rels), C)
            theirs = gap_lower_central_factors(groups[t].gap(), C)
            assert mine == theirs, (name, t, mine, theirs)


def test_pipeline_barcodes():
    for name, (make, _, max_layer) in pipeline_complexes().items():
        layers = range(1, min(max_layer, LOOPING_MAX_LAYER.get(name, 3)) + 1)
        looping = ref.looping_lcs_barcodes(make(), layers)
        nested = make().lcs_barcodes(max_layer = max(layers))
        for k in layers:
            assert sorted(looping[k]) == sorted(nested[k]), (name, k)
            assert bar_counts(looping[k]) == EXPECTED[name][k], (name, k)


# ---------------------------------------------------------------------
# 4. Stored link presentations
# ---------------------------------------------------------------------

def test_link_presentations_match_hap():
    # The Wirtinger presentations of lcq_persistence.examples are those of
    # HAP's KnotGroup(PureCubicalKnot(coords)), with the generators of
    # each coarser link a prefix of the finer one's.
    if not libgap.eval('IsPackageLoaded("hap")').sage():
        # HAP warns on load when Asymptote (asy, only used to draw knots)
        # is not installed; binding ASY_PATH beforehand skips that check.
        libgap.eval('ASY_PATH := "asy "')
        libgap.LoadPackage('hap')
        if not libgap.eval('IsPackageLoaded("hap")').sage():
            skip('needs the GAP package HAP')
    for name, (coords_list, n_generators, relators) in \
            examples.LINK_FILTRATIONS.items():
        groups = [libgap.KnotGroup(libgap.PureCubicalKnot(coords))
                  for coords in coords_list]
        names = [[str(g) for g in libgap.FreeGeneratorsOfFpGroup(G)] for G in groups]
        assert [len(gens) for gens in names] == n_generators, name
        assert all(names[t] == names[t - 1][:len(names[t])]
                   for t in range(1, len(names))), name
        assert [[int(letter) for letter in libgap.LetterRepAssocWord(r)]
                for r in libgap.RelatorsOfFpGroup(groups[0])] == relators, name
        # Killing the generators that drop out (the caps of the filtration)
        # gives HAP's group of the coarser link: the same simplified
        # presentation. So they are meridians of the removed components, up
        # to the relators.
        F = libgap.FreeGroupOfFpGroup(groups[0])
        f = libgap.GeneratorsOfGroup(F)
        rels = list(libgap.RelatorsOfFpGroup(groups[0]))
        for t, n in enumerate(n_generators):
            capped = F / (rels + [f[i] for i in range(n, n_generators[0])])
            ours, hap = (libgap.SimplifiedFpGroup(G) for G in (capped, groups[t]))
            assert str(libgap.RelatorsOfFpGroup(ours)) == \
                str(libgap.RelatorsOfFpGroup(hap)), (name, t)
            assert gap_length(libgap.GeneratorsOfGroup(ours)) == \
                gap_length(libgap.GeneratorsOfGroup(hap)), (name, t)


# ---------------------------------------------------------------------

TESTS = [
    test_hnf_and_smith_form,
    test_examples_match_gap,
    test_examples_barcodes_match_gap,
    test_small_filtrations_match_gap,
    test_random_presentations,
    test_random_filtrations,
    test_restarts,
    test_free_generators,
    test_matchings_match_digraph,
    test_nested_presentations,
    test_pipeline_barcodes,
    test_link_presentations_match_hap,
]


def main(tests):
    failed = []
    for test in tests:
        start = time.perf_counter()
        try:
            test()
        except unittest.SkipTest as reason:
            print(f'skip  {test.__name__}: {reason}')
        except Exception: # noqa: BLE001 (report every failing test, then go on)
            failed.append(test.__name__)
            print(f'FAIL  {test.__name__}:')
            traceback.print_exc(limit = 4)
        else:
            print(f'ok    {test.__name__} ({time.perf_counter() - start:.1f} s)')
        sys.stdout.flush()
    print()
    if failed:
        print(f'{len(failed)} of {len(tests)} tests FAILED: {", ".join(failed)}')
        sys.exit(1)
    print(f'All {len(tests)} tests passed (or skipped).')


if __name__ == '__main__':
    main(TESTS)
