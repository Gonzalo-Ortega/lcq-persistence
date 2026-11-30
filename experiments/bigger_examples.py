"""
The bigger examples: filtrations of real data sets, with up to a million
cells and tens of thousands of levels. run_experiments.py runs them as the
experiment `bigger`. Their data (about 20 MB) is downloaded the first time,
to examples.DATA_DIR.

Interlocked molecules, from the Crystallography Open Database (COD). As in
examples.borromean_molecule: the complement of the union of balls around
the atoms of interlocked rings, and the same rings pulled apart
(`_detached`), an unlink with the same persistent homology, bar for bar.

    solomon_molecule       a Solomon link of two Ir metallacycles (COD
                           4128336, linking number 2), without its Ag ions
    star_of_david_molecule a Star of David catenane (COD 1551402, linking
                           number 3), without its Fe ions
    chainmail_molecule     12 rings of a chainmail of Cu metallacycles (COD
                           1551478): no two rings are linked, but four
                           triples of rings are Borromean rings

The rings of the last two touch before their small aromatic rings close, so
each ring is replaced by its shortest cycle of bonds, sampled every 0.35 A.

Protein links, from the Protein Data Bank (PDB), as LinkProt lists them:
two loops of the C-alpha trace, each closed by a disulfide bond and sampled
every 0.35 A, as found and pulled apart.

    hopf_protein           the Hopf link of the two chains of the citrate
                           synthase of Pyrobaculum aerophilum (2IBP)
    solomon_protein        a Solomon link (5A3L, chain A)

For the links, the radius shrinks from just below half the distance between
the rings, where balls of different rings never meet (so the rings pulled
apart have the same persistent homology), into the window where the balls
form one solid torus per ring: the last level is the complement of the
link. There the layers are Z^2, Z/n, (Z/n)^2 for two rings with linking
number n, and Z^2, Z, Z^2 for two unlinked rings.

Point clouds of the persistent homology benchmark of Otter et al., "A
roadmap for the computation of persistent homology" (EPJ Data Science,
2017): the dragon (1000 and 2000 points), the Klein bottle (900 points),
1000 random points in R^8 and a Vicsek model of flocking (300 particles).
Their Rips filtrations, one level per edge length, start at the first scale
where b_1 <= 40 (layer 2 has b_1 (b_1 - 1) / 2 generators there) and end
where the last loop dies, or at a million cells.

The radii and the scales were found once, with GUDHI. For the links, the
tube window comes from the Betti numbers of the union of balls (its alpha
complex) on a grid of radii, and half the distance between the rings from
their two closest points; the largest radius is lowered further while b_1
would pass 12, since layer 3 has about b_1^3 / 3 generators. For the
benchmark, the scales come from the H_1 barcode of the Rips filtration,
with its simplices counted beforehand to stay within a million cells.

Each function returns a C2CWComplex with X.points and X.scales, and
X.radii = (largest, smallest radius) for the ball complements, for their
persistent homology with GUDHI.
"""

import itertools
import os
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import shortest_path
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))), 'src')) # the code of this repository

from lcq_persistence import C2CWComplex, examples
from lcq_persistence.filtrations import (
    alpha_complement_filtration,
    rips_simplex_tree,
)

PDB_URL = 'https://files.rcsb.org/download/{}.pdb'
ROADMAP_URL = ('https://raw.githubusercontent.com/n-otter/PH-roadmap/master/'
               'data_sets/roadmap_datasets_point_cloud/{}')


def ball_complement(points, max_radius, min_radius):
    """The complement of the union of balls around the points, as the radius
    shrinks from max_radius to min_radius, one level per alpha value (as
    examples.borromean_molecule)."""
    cells, radii = alpha_complement_filtration(
        points, max_radius = max_radius, min_radius = min_radius, n_levels = None,
        return_scales = True)
    X = C2CWComplex(*cells)
    X.scales, X.scale_label, X.points = radii, '$r$', points
    X.radii = (max_radius, min_radius)
    return X


def link_complement(rings, max_radius, min_radius, detached = False):
    """ball_complement of the rings (point clouds), as found or detached:
    moved along the x axis, each one past the ones before it with a gap of
    4 max_radius + 10, so that balls of different rings never meet (an
    unlink of the same rings)."""
    if detached:
        moved, right = [], None
        for ring in rings:
            if right is not None:
                ring = ring + [right + 4 * max_radius + 10 - ring[:, 0].min(), 0, 0]
            moved.append(ring)
            right = ring[:, 0].max()
        rings = moved
    return ball_complement(np.vstack(rings), max_radius, min_radius)


def rips(points, low, high):
    """The Rips filtration (2-skeleton) from scale low to high, one level per
    edge length (as examples.torus_rips)."""
    st, scales = rips_simplex_tree(
        points, rips_type = 'traditional', min_edge_length = low,
        max_edge_length = high, n_levels = None, max_dimension = 2,
        return_scales = True)
    X = C2CWComplex.from_simplex_tree(st, points)
    X.scales = scales
    return X


def sample_polygon(vertices, spacing = 0.35):
    """Points every spacing (or closer) along the closed polygon."""
    closed = np.vstack([vertices, vertices[:1]])
    parts = []
    for p, q in itertools.pairwise(closed):
        n = max(1, int(np.ceil(np.linalg.norm(q - p) / spacing)))
        parts.append(p + np.outer(np.arange(n) / n, q - p))
    return np.vstack(parts)


# Molecules of the Crystallography Open Database, read as in examples.py

def molecules(cod_id, drop = (), min_atoms = 100):
    """The heavy atoms of a 3 x 3 x 3 block of unit cells of a COD structure
    without the elements in drop (template ions, bonded to two rings),
    their elements, and its molecules of at least min_atoms atoms (arrays of
    atom indices), nearest the middle of the block first."""
    path = examples._download(examples._COD_URL.format(cod_id), f'cod_{cod_id}.cif')
    points, elements = examples._crystal_block(path)
    keep = ~np.isin(elements, drop)
    points, elements = points[keep], elements[keep]
    components = examples._bonded_components(points, elements)
    sizes = np.bincount(components)
    found = [np.flatnonzero(components == c)
             for c in np.flatnonzero(sizes >= min_atoms)]
    middle = points.mean(axis = 0)
    found.sort(key = lambda atoms:
               np.linalg.norm(points[atoms].mean(axis = 0) - middle))
    return points, elements, found


def nested_rings(cod_id, drop, n_rings):
    """The n_rings interlocked rings nearest the middle of the block: the
    molecules whose centroids are within 4 A of that of the molecule
    nearest the middle (interlocked rings are nested)."""
    points, elements, found = molecules(cod_id, drop)
    centroids = np.array([points[atoms].mean(axis = 0) for atoms in found])
    near = np.linalg.norm(centroids - centroids[0], axis = 1) < 4
    if near.sum() != n_rings:
        raise ValueError(f'COD {cod_id}: {near.sum()} nested rings, not {n_rings}')
    return points, elements, [atoms for atoms, n in zip(found, near) if n]


def main_cycle(points, elements, atoms):
    """The shortest cycle of bonds around a macrocycle, as the positions of
    its atoms in order: of the shortest cycles through each bond (a breadth
    first search without the bond), the longest one. The bonds of its small
    aromatic rings have short ones."""
    radii = np.array([examples._COVALENT_RADII.get(e, 1.5) for e in elements[atoms]])
    x = points[atoms]
    bonds = cKDTree(x).query_pairs(2 * radii.max() + 0.45, output_type = 'ndarray')
    lengths = np.linalg.norm(x[bonds[:, 0]] - x[bonds[:, 1]], axis = 1)
    bonds = bonds[lengths < radii[bonds[:, 0]] + radii[bonds[:, 1]] + 0.45]
    bonds = bonds[np.lexsort((bonds[:, 1], bonds[:, 0]))]
    best = []
    for k, (u, v) in enumerate(bonds):
        others = np.delete(bonds, k, axis = 0)
        graph = coo_matrix((np.ones(len(others)), (others[:, 0], others[:, 1])),
                           shape = (len(x), len(x))).tocsr()
        distance, previous = shortest_path(graph, directed = False, unweighted = True,
                                           indices = u, return_predecessors = True)
        if np.isfinite(distance[v]) and distance[v] + 1 > len(best):
            best = [v]
            while best[-1] != u:
                best.append(previous[best[-1]])
    return x[best]


def chainmail_rings(n_rings = 12):
    """The main cycles of n_rings rings of the chainmail of COD 1551478: the
    ring nearest the middle of the block and, breadth first, the rings in
    contact with them (atoms closer than 4 A), among the 40 nearest."""
    points, elements, found = molecules(1551478, min_atoms = 300)
    found = found[:40]
    trees = [cKDTree(points[atoms]) for atoms in found]
    contacts = {i: [] for i in range(len(found))}
    for i, j in itertools.combinations(range(len(found)), 2):
        if trees[i].sparse_distance_matrix(trees[j], 4.0).nnz:
            contacts[i].append(j)
            contacts[j].append(i)
    members, frontier = [0], [0]
    while frontier and len(members) < n_rings:
        frontier = [j for i in frontier for j in contacts[i] if j not in members]
        frontier = list(dict.fromkeys(frontier))[:n_rings - len(members)]
        members += frontier
    return [sample_polygon(main_cycle(points, elements, found[i])) for i in members]


# Protein loops of the Protein Data Bank

def protein_loops(pdb_id, chains):
    """The loops of a PDB entry closed by a disulfide bond within one of the
    chains (SSBOND records): the C-alpha atoms from one cysteine to the
    other and their two sulfur atoms, as closed polygons, sampled every
    0.35 A. Only the first model and alternate location are read."""
    path = examples._download(PDB_URL.format(pdb_id), f'{pdb_id}.pdb')
    atoms, traces, bridges = {}, {}, []
    with open(path) as pdb:
        for line in pdb:
            record = line[:6]
            if record == 'ENDMDL':
                break
            if record in ('ATOM  ', 'HETATM') and line[16] in ' A':
                key = (line[21], int(line[22:26]), line[12:16].strip())
                if key not in atoms:
                    atoms[key] = np.array([float(line[i:i + 8]) for i in (30, 38, 46)])
                    if key[2] == 'CA' and record == 'ATOM  ':
                        traces.setdefault(key[0], []).append(key)
            elif record == 'SSBOND' and line[15] == line[29] and line[15] in chains:
                bridges.append((line[15], int(line[17:21]), int(line[31:35])))
    loops = []
    for chain, a, b in bridges:
        trace = traces[chain]
        start, end = sorted(trace.index((chain, residue, 'CA')) for residue in (a, b))
        polygon = [atoms[key] for key in trace[start:end + 1]]
        polygon += [atoms[(chain, trace[i][1], 'SG')] for i in (end, start)]
        loops.append(sample_polygon(np.array(polygon)))
    return loops


def roadmap_points(file_name):
    """A point cloud of the PH benchmark of Otter et al.
    (github.com/n-otter/PH-roadmap)."""
    return np.loadtxt(examples._download(ROADMAP_URL.format(file_name), file_name))


# The examples: radii from just below half the distance between the rings
# into their tube window, and Rips scales from where b1 <= 40 (see above).

def solomon_molecule(detached = False):
    points, _, rings = nested_rings(4128336, drop = ('Ag',), n_rings = 2)
    return link_complement([points[atoms] for atoms in rings], 1.67, 1.55, detached)


def star_of_david_molecule(detached = False):
    points, elements, rings = nested_rings(1551402, drop = ('Fe',), n_rings = 2)
    cycles = [sample_polygon(main_cycle(points, elements, atoms)) for atoms in rings]
    return link_complement(cycles, 1.40, 0.66, detached)


def chainmail_molecule(detached = False):
    return link_complement(chainmail_rings(12), 1.66, 0.78, detached)


def hopf_protein(detached = False):
    return link_complement(protein_loops('2IBP', 'AB'), 1.80, 0.87, detached)


def solomon_protein(detached = False):
    return link_complement(protein_loops('5A3L', 'A'), 1.91, 0.89, detached)


def roadmap_dragon(n_points = 1000):
    scales = {1000: (0.01711, 0.02532), 2000: (0.01465, 0.02175)}[n_points]
    return rips(roadmap_points(f'dragon_vrip.ply.txt_{n_points}_.txt'), *scales)


def roadmap_klein_bottle():
    return rips(roadmap_points('klein_bottle_pointcloud_new_900.txt'), 0.9063, 1.744)


def roadmap_random():
    return rips(roadmap_points('random_point_cloud_1000_8_.txt'), 0.65, 0.7497)


def roadmap_vicsek():
    return rips(roadmap_points('Vicsek__particles_300_distance_1_noise_2_v0_0.03_'
                               'box_7_timestep_600_of_600.txt'), 3.001, 3.916)


# name: (function building the complex, class, data)
BIGGER = {
    'solomon_molecule': (solomon_molecule, 3, 'COD 4128336'),
    'solomon_detached': (lambda: solomon_molecule(detached = True), 3, 'COD 4128336'),
    'star_of_david_molecule': (star_of_david_molecule, 3, 'COD 1551402'),
    'star_of_david_detached': (lambda: star_of_david_molecule(detached = True), 3,
                               'COD 1551402'),
    'chainmail_molecule': (chainmail_molecule, 3, 'COD 1551478'),
    'chainmail_detached': (lambda: chainmail_molecule(detached = True), 3,
                           'COD 1551478'),
    'hopf_protein': (hopf_protein, 3, 'PDB 2IBP'),
    'hopf_protein_detached': (lambda: hopf_protein(detached = True), 3, 'PDB 2IBP'),
    'solomon_protein': (solomon_protein, 3, 'PDB 5A3L'),
    'solomon_protein_detached': (lambda: solomon_protein(detached = True), 3,
                                 'PDB 5A3L'),
    'roadmap_dragon_1000': (roadmap_dragon, 2, 'PH roadmap'),
    'roadmap_dragon_2000': (lambda: roadmap_dragon(2000), 2, 'PH roadmap'),
    'roadmap_klein_bottle': (roadmap_klein_bottle, 2, 'PH roadmap'),
    'roadmap_random': (roadmap_random, 2, 'PH roadmap'),
    'roadmap_vicsek': (roadmap_vicsek, 2, 'PH roadmap'),
}
