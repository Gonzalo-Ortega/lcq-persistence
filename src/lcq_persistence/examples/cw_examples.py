"""
Prints the LCS barcodes of the handmade CW complexes and link-complement
filtrations of complexes.py, layers 1 to 3.

Run with  python -m lcq_persistence.examples.cw_examples
"""

from lcq_persistence.examples import complexes as cx

EXAMPLES = [
    ('Big torus', cx.big_torus_complex),
    ('Small squared torus', cx.small_squared_torus_complex),
    ('Small squared (not) RP2', cx.small_squared_not_RP2_complex),
    ('Simplicial RP2', cx.simplicial_RP2_complex),
    ('Wedge filtration', cx.wedge_filtration_complex),
    ('Torus filtration', cx.torus_filtration_complex),
    ('Unlinked filtration', cx.unlinked_filtration_complex),
    ('Linked filtration', cx.linked_filtration_complex),
    ('Borromean filtration', cx.borromean_filtration_complex),
]

def main(max_layer = 3):
    for number, (name, build) in enumerate(EXAMPLES, start = 1):
        print(f'\nEXAMPLE {number}: {name}')
        for layer, bars in build().lcs_barcodes(max_layer = max_layer).items():
            print(f'  LCQ{layer}: {bars}')

if __name__ == "__main__":
    main()
