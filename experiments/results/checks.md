| where | check | expected | obtained | |
| --- | --- | --- | --- | --- |
| Sec. 6, point clouds | X2: cells, levels, steps, h | {'cells': 63496, 'levels': 3880, 'full': 1, 'restart': 1, 'closure': 16, 'unchanged': 3862, 'h': 153} | {'cells': 63496, 'levels': 3880, 'full': 1, 'restart': 1, 'closure': 16, 'unchanged': 3862, 'h': 153} | PASS |
| Sec. 6, point clouds | Y2: cells, levels, steps, h | {'cells': 44262, 'levels': 2984, 'full': 1, 'restart': 1, 'closure': 13, 'unchanged': 2969, 'h': 105} | {'cells': 44262, 'levels': 2984, 'full': 1, 'restart': 1, 'closure': 13, 'unchanged': 2969, 'h': 105} | PASS |
| new | X3: cells, levels, steps, h | {'cells': 63496, 'levels': 2464, 'full': 1, 'restart': 0, 'closure': 4, 'unchanged': 2459, 'h': 55} | {'cells': 63496, 'levels': 2464, 'full': 1, 'restart': 0, 'closure': 4, 'unchanged': 2459, 'h': 55} | PASS |
| new | Y3: cells, levels, steps, h | {'cells': 44262, 'levels': 1834, 'full': 1, 'restart': 1, 'closure': 2, 'unchanged': 1830, 'h': 30} | {'cells': 44262, 'levels': 1834, 'full': 1, 'restart': 1, 'closure': 2, 'unchanged': 1830, 'h': 30} | PASS |
| new | torus: cells, levels, steps, h | {'cells': 100391, 'levels': 3810, 'full': 1, 'restart': 0, 'closure': 5, 'unchanged': 3804, 'h': 91} | {'cells': 100391, 'levels': 3810, 'full': 1, 'restart': 0, 'closure': 5, 'unchanged': 3804, 'h': 91} | PASS |
| new | klein: cells, levels, steps, h | {'cells': 99814, 'levels': 3801, 'full': 1, 'restart': 0, 'closure': 5, 'unchanged': 3795, 'h': 91} | {'cells': 99814, 'levels': 3801, 'full': 1, 'restart': 0, 'closure': 5, 'unchanged': 3795, 'h': 91} | PASS |
| new | rp2w: cells, levels, steps, h | {'cells': 73225, 'levels': 2832, 'full': 1, 'restart': 0, 'closure': 2, 'unchanged': 2829, 'h': 14} | {'cells': 73225, 'levels': 2832, 'full': 1, 'restart': 0, 'closure': 2, 'unchanged': 2829, 'h': 14} | PASS |
| Sec. 6, App. E | X2: generators and relators of the first level | [27, 7993] | [27, 7993] | PASS |
| Sec. 6, App. E | Y2: generators and relators of the first level | [25, 5796] | [25, 5796] | PASS |
| Sec. 6, point clouds | X2: infinite bars of lcq_1 | 2 | 2 | PASS |
| Sec. 6, point clouds | Y2: infinite bars of lcq_1 | 2 | 2 | PASS |
| Sec. 6, point clouds | X2: lcq_2 (bars, infinite), last death | [[136, 0], 57.78] | [(136, 0), 57.78] | PASS |
| Sec. 6, point clouds | Y2: lcq_2 (bars, infinite) | [94, 1] | (94, 1) | PASS |
| new | X3: lcq_1, deaths | {54.47: 1, 55.82: 1, 56.74: 1, 'inf': 2} | {'inf': 2, 54.47: 1, 55.82: 1, 56.74: 1} | PASS |
| new | X3: lcq_2, deaths | {54.47: 4, 55.82: 3, 56.74: 2, 57.78: 1} | {54.47: 4, 55.82: 3, 56.74: 2, 57.78: 1} | PASS |
| new | X3: lcq_3, deaths | {54.47: 20, 55.82: 12, 56.74: 6, 57.78: 2} | {54.47: 20, 55.82: 12, 56.74: 6, 57.78: 2} | PASS |
| new | Y3: lcq_1 (bars, infinite) | (4, 2) | (4, 2) | PASS |
| new | Y3: lcq_2 (bars, infinite) | (6, 1) | (6, 1) | PASS |
| new | Y3: lcq_3 (bars, infinite) | (20, 2) | (20, 2) | PASS |
| new | torus: lcq_1, lcq_2, lcq_3 over Q (bars, infinite) | [(6, 2), (15, 0), (70, 0)] | [(6, 2), (15, 0), (70, 0)] | PASS |
| new | torus: lcq_1, lcq_2, lcq_3 over F3 (bars, infinite) | [(6, 2), (15, 0), (70, 0)] | [(6, 2), (15, 0), (70, 0)] | PASS |
| new | torus: lcq_1, lcq_2, lcq_3 over F2 (bars, infinite) | [(6, 2), (15, 0), (70, 0)] | [(6, 2), (15, 0), (70, 0)] | PASS |
| new | klein: lcq_1, lcq_2, lcq_3 over Q (bars, infinite) | [(6, 1), (15, 0), (70, 0)] | [(6, 1), (15, 0), (70, 0)] | PASS |
| new | klein: lcq_1, lcq_2, lcq_3 over F3 (bars, infinite) | [(6, 1), (15, 0), (70, 0)] | [(6, 1), (15, 0), (70, 0)] | PASS |
| new | klein: lcq_1, lcq_2, lcq_3 over F2 (bars, infinite) | [(6, 2), (15, 1), (70, 1)] | [(6, 2), (15, 1), (70, 1)] | PASS |
| new | rp2w: lcq_1, lcq_2, lcq_3 over Q (bars, infinite) | [(3, 1), (3, 0), (8, 0)] | [(3, 1), (3, 0), (8, 0)] | PASS |
| new | rp2w: lcq_1, lcq_2, lcq_3 over F3 (bars, infinite) | [(3, 1), (3, 0), (8, 0)] | [(3, 1), (3, 0), (8, 0)] | PASS |
| new | rp2w: lcq_1, lcq_2, lcq_3 over F2 (bars, infinite) | [(3, 2), (3, 1), (8, 2)] | [(3, 2), (3, 1), (8, 2)] | PASS |
| new | PH torus,F2: infinite bars of H_1, H_2 | (2, 1) | (2, 1) | PASS |
| new | PH klein,F2: infinite bars of H_1, H_2 | (2, 1) | (2, 1) | PASS |
| new | PH rp2w,F2: infinite bars of H_1, H_2 | (2, 1) | (2, 1) | PASS |
| new | PH torus,F3: infinite bars of H_1, H_2 | (2, 1) | (2, 1) | PASS |
| new | PH klein,F3: infinite bars of H_1, H_2 | (1, 0) | (1, 0) | PASS |
| new | PH rp2w,F3: infinite bars of H_1, H_2 | (1, 0) | (1, 0) | PASS |
| new | PH X2: births of the infinite H_2 bars | [57.78] | [57.78] | PASS |
| new | PH X2: H_1 bars that end at 57.78 | 0 | 0 | PASS |
| App. E, by hand | handmade_torus: lcq_1 over Q | [((0, None), 1), ((1, None), 1)] | [((0, None), 1), ((1, None), 1)] | PASS |
| App. E, by hand | handmade_torus: lcq_2 over Q | [((1, 2), 1)] | [((1, 2), 1)] | PASS |
| App. E, by hand | handmade_torus: lcq_3 over Q | [((1, 2), 2)] | [((1, 2), 2)] | PASS |
| App. E, by hand | handmade_wedge: lcq_1 over Q | [((0, None), 1), ((1, None), 1)] | [((0, None), 1), ((1, None), 1)] | PASS |
| App. E, by hand | handmade_wedge: lcq_2 over Q | [((1, None), 1)] | [((1, None), 1)] | PASS |
| App. E, by hand | handmade_wedge: lcq_3 over Q | [((1, None), 2)] | [((1, None), 2)] | PASS |
| Sec. 6, links; Ex. 18 | unlink_complement: ranks of the layers 1-5 at level 0 | [3, 3, 8, 18, 48] | [3, 3, 8, 18, 48] | PASS |
| Sec. 6, links | unlink_complement: lcq_1 over Q (class 3) | [((0, 1), 1), ((0, 2), 1), ((0, None), 1)] | [((0, 1), 1), ((0, 2), 1), ((0, None), 1)] | PASS |
| Sec. 6, links | unlink_complement: lcq_1 over Q (class 5) | [((0, 1), 1), ((0, 2), 1), ((0, None), 1)] | [((0, 1), 1), ((0, 2), 1), ((0, None), 1)] | PASS |
| Sec. 6, links | unlink_complement: lcq_2 over Q (class 3) | [((0, 1), 2), ((0, 2), 1)] | [((0, 1), 2), ((0, 2), 1)] | PASS |
| Sec. 6, links | unlink_complement: lcq_2 over Q (class 5) | [((0, 1), 2), ((0, 2), 1)] | [((0, 1), 2), ((0, 2), 1)] | PASS |
| Sec. 6, links | unlink_complement: lcq_3 over Q (class 3) | [((0, 1), 6), ((0, 2), 2)] | [((0, 1), 6), ((0, 2), 2)] | PASS |
| Sec. 6, links | unlink_complement: lcq_3 over Q (class 5) | [((0, 1), 6), ((0, 2), 2)] | [((0, 1), 6), ((0, 2), 2)] | PASS |
| Sec. 6, links; Ex. 18 | hopf_chain_complement: ranks of the layers 1-5 at level 0 | [3, 1, 2, 3, 6] | [3, 1, 2, 3, 6] | PASS |
| Sec. 6, links | hopf_chain_complement: lcq_1 over Q (class 3) | [((0, 1), 1), ((0, 2), 1), ((0, None), 1)] | [((0, 1), 1), ((0, 2), 1), ((0, None), 1)] | PASS |
| Sec. 6, links | hopf_chain_complement: lcq_1 over Q (class 5) | [((0, 1), 1), ((0, 2), 1), ((0, None), 1)] | [((0, 1), 1), ((0, 2), 1), ((0, None), 1)] | PASS |
| Sec. 6, links | hopf_chain_complement: lcq_2 over Q (class 3) | [((0, 1), 1)] | [((0, 1), 1)] | PASS |
| Sec. 6, links | hopf_chain_complement: lcq_2 over Q (class 5) | [((0, 1), 1)] | [((0, 1), 1)] | PASS |
| Sec. 6, links | hopf_chain_complement: lcq_3 over Q (class 3) | [((0, 1), 2)] | [((0, 1), 2)] | PASS |
| Sec. 6, links | hopf_chain_complement: lcq_3 over Q (class 5) | [((0, 1), 2)] | [((0, 1), 2)] | PASS |
| Sec. 6, links; Ex. 18 | borromean_complement: ranks of the layers 1-5 at level 0 | [3, 3, 6, 12, 30] | [3, 3, 6, 12, 30] | PASS |
| Sec. 6, links | borromean_complement: lcq_1 over Q (class 3) | [((0, 1), 1), ((0, 2), 1), ((0, None), 1)] | [((0, 1), 1), ((0, 2), 1), ((0, None), 1)] | PASS |
| Sec. 6, links | borromean_complement: lcq_1 over Q (class 5) | [((0, 1), 1), ((0, 2), 1), ((0, None), 1)] | [((0, 1), 1), ((0, 2), 1), ((0, None), 1)] | PASS |
| Sec. 6, links | borromean_complement: lcq_2 over Q (class 3) | [((0, 1), 2), ((0, 2), 1)] | [((0, 1), 2), ((0, 2), 1)] | PASS |
| Sec. 6, links | borromean_complement: lcq_2 over Q (class 5) | [((0, 1), 2), ((0, 2), 1)] | [((0, 1), 2), ((0, 2), 1)] | PASS |
| Sec. 6, links | borromean_complement: lcq_3 over Q (class 3) | [((0, 1), 4), ((0, 2), 2)] | [((0, 1), 4), ((0, 2), 2)] | PASS |
| Sec. 6, links | borromean_complement: lcq_3 over Q (class 5) | [((0, 1), 4), ((0, 2), 2)] | [((0, 1), 4), ((0, 2), 2)] | PASS |
| Sec. 6, molecules | borromean_molecule: levels | 97 | 97 | PASS |
| Sec. 6, molecules | detached_rings: levels | 98 | 98 | PASS |
| Sec. 6, molecules | borromean_molecule: lcq_1 over Q (bars, infinite) | (21, 3) | (21, 3) | PASS |
| Sec. 6, molecules | borromean_molecule: lcq_2 over Q (bars, infinite) | (66, 3) | (66, 3) | PASS |
| Sec. 6, molecules | borromean_molecule: lcq_3 over Q (bars, infinite) | (294, 6) | (294, 6) | PASS |
| Sec. 6, molecules | detached_rings: lcq_1 over Q (bars, infinite) | (21, 3) | (21, 3) | PASS |
| Sec. 6, molecules | detached_rings: lcq_2 over Q (bars, infinite) | (66, 3) | (66, 3) | PASS |
| Sec. 6, molecules | detached_rings: lcq_3 over Q (bars, infinite) | (296, 8) | (296, 8) | PASS |
| new | catenane_molecule: lcq_2 over Q (bars, infinite) | (136, 0) | (136, 0) | PASS |
| new | detached_catenane: lcq_2 over Q (bars, infinite) | (137, 1) | (137, 1) | PASS |
| Sec. 6, molecules | borromean_molecule against detached_rings: equal barcodes | {'H1': True, 'H2': True, 'Q,1': True, 'Q,2': True, 'Q,3': False} | {'H1': True, 'H2': True, 'Q,1': True, 'Q,2': True, 'Q,3': False} | PASS |
| new | catenane_molecule against detached_catenane: equal barcodes | {'H1': True, 'H2': True, 'Q,1': True, 'Q,2': False} | {'H1': True, 'H2': True, 'Q,1': True, 'Q,2': False} | PASS |
| Sec. 6, App. E | X2: the layers and barcodes of GAP's nq | [True, True] | [True, True] | PASS |
| Sec. 6, App. E | Y2: the layers and barcodes of GAP's nq | [True, True] | [True, True] | PASS |
| Sec. 6, App. E | X3: the layers and barcodes of GAP's nq | [True, True] | [True, True] | PASS |
| Sec. 6, App. E | Y3: the layers and barcodes of GAP's nq | [True, True] | [True, True] | PASS |
| Sec. 6, App. E | torus: the layers and barcodes of GAP's nq | [True, True] | [True, True] | PASS |
| Sec. 6, App. E | klein: the layers and barcodes of GAP's nq | [True, True] | [True, True] | PASS |
| Sec. 6, App. E | rp2w: the layers and barcodes of GAP's nq | [True, True] | [True, True] | PASS |
| Sec. 6, App. E | handmade_torus: the layers and barcodes of GAP's nq | [True, True] | [True, True] | PASS |
| Sec. 6, App. E | handmade_wedge: the layers and barcodes of GAP's nq | [True, True] | [True, True] | PASS |
| Sec. 6, App. E | unlink_complement,3: the layers and barcodes of GAP's nq | [True, True] | [True, True] | PASS |
| Sec. 6, App. E | unlink_complement,5: the layers and barcodes of GAP's nq | [True, True] | [True, True] | PASS |
| Sec. 6, App. E | hopf_chain_complement,3: the layers and barcodes of GAP's nq | [True, True] | [True, True] | PASS |
| Sec. 6, App. E | hopf_chain_complement,5: the layers and barcodes of GAP's nq | [True, True] | [True, True] | PASS |
| Sec. 6, App. E | borromean_complement,3: the layers and barcodes of GAP's nq | [True, True] | [True, True] | PASS |
| Sec. 6, App. E | borromean_complement,5: the layers and barcodes of GAP's nq | [True, True] | [True, True] | PASS |
| Sec. 6, App. E | borromean_molecule: the layers and barcodes of GAP's nq | [True, True] | [True, True] | PASS |
| Sec. 6, App. E | detached_rings: the layers and barcodes of GAP's nq | [True, True] | [True, True] | PASS |
| Sec. 6, App. E | catenane_molecule: the layers and barcodes of GAP's nq | [True, True] | [True, True] | PASS |
| Sec. 6, App. E | detached_catenane: the layers and barcodes of GAP's nq | [True, True] | [True, True] | PASS |
| notes | solomon_molecule: cells, levels, layers at the last level | [6065, 175, [[2, []], [0, [2]], [0, [2, 2]]]] | [6065, 175, [[2, []], [0, [2]], [0, [2, 2]]]] | PASS |
| notes | solomon_detached: cells, levels, layers at the last level | [6025, 175, [[2, []], [1, []], [2, []]]] | [6025, 175, [[2, []], [1, []], [2, []]]] | PASS |
| notes | star_of_david_molecule: cells, levels, layers at the last level | [39141, 761, [[2, []], [0, [3]], [0, [3, 3]]]] | [39141, 761, [[2, []], [0, [3]], [0, [3, 3]]]] | PASS |
| notes | star_of_david_detached: cells, levels, layers at the last level | [40629, 761, [[2, []], [1, []], [2, []]]] | [40629, 761, [[2, []], [1, []], [2, []]]] | PASS |
| notes | chainmail_molecule: cells, levels, layers at the last level | [279885, 488, [[12, []], [66, []], [567, []]]] | [279885, 488, [[12, []], [66, []], [567, []]]] | PASS |
| notes | chainmail_detached: cells, levels, layers at the last level | [257489, 530, [[12, []], [66, []], [572, []]]] | [257489, 530, [[12, []], [66, []], [572, []]]] | PASS |
| notes | hopf_protein: cells, levels, layers at the last level | [462665, 3735, [[2, []], [0, []], [0, []]]] | [462665, 3735, [[2, []], [0, []], [0, []]]] | PASS |
| notes | hopf_protein_detached: cells, levels, layers at the last level | [462105, 3735, [[2, []], [1, []], [2, []]]] | [462105, 3735, [[2, []], [1, []], [2, []]]] | PASS |
| notes | solomon_protein: cells, levels, layers at the last level | [117797, 854, [[2, []], [0, [2]], [0, [2, 2]]]] | [117797, 854, [[2, []], [0, [2]], [0, [2, 2]]]] | PASS |
| notes | solomon_protein_detached: cells, levels, layers at the last level | [120717, 854, [[2, []], [1, []], [2, []]]] | [120717, 854, [[2, []], [1, []], [2, []]]] | PASS |
| notes | roadmap_dragon_1000: cells, levels, layers at the last level | [273516, 13724, [[0, []], [0, []]]] | [273516, 13724, [[0, []], [0, []]]] | PASS |
| notes | roadmap_dragon_2000: cells, levels, layers at the last level | [998360, 37893, [[0, []], [0, []]]] | [998360, 37893, [[0, []], [0, []]]] | PASS |
| notes | roadmap_klein_bottle: cells, levels, layers at the last level | [999863, 26207, [[1, []], [0, []]]] | [999863, 26207, [[1, []], [0, []]]] | PASS |
| notes | roadmap_random: cells, levels, layers at the last level | [386980, 19696, [[0, []], [0, []]]] | [386980, 19696, [[0, []], [0, []]]] | PASS |
| notes | roadmap_vicsek: cells, levels, layers at the last level | [835507, 7140, [[0, []], [0, []]]] | [835507, 7140, [[0, []], [0, []]]] | PASS |
