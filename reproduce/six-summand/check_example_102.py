"""Check the worked example for catalogue index 102 in the original coordinates."""
from itertools import combinations
import json
from pathlib import Path


def span_points(basis):
    """Index the span by the bit masks of its coordinates in basis order."""
    points = [0]
    for vector in basis:
        points += [point ^ vector for point in points]
    return points


def derivative(table, directions, point):
    return sum(table[point ^ shift] for shift in span_points(directions)) % 2


def anf_degree(values, dimension):
    coefficients = list(values)
    for coordinate in range(dimension):
        bit = 1 << coordinate
        for mask in range(len(coefficients)):
            if mask & bit:
                coefficients[mask] ^= coefficients[mask ^ bit]
    return max(mask.bit_count() for mask, coefficient in enumerate(coefficients) if coefficient)


def main():
    root = Path(__file__).resolve().parent
    forms = [line[2:] for line in (root / 'class-rm48h-rep.txt').read_text().splitlines()
             if line.startswith('Q=')]
    monomials = [sum(1 << (int(i) - 1) for i in term) for term in forms[102].split('+') if term]
    quartic_table = [
        sum((point & mask) == mask for mask in monomials) % 2 for point in range(256)
    ]
    cubic_mask = 0b111  # X_1 X_2 X_3
    example_table = [
        value ^ ((point & cubic_mask) == cubic_mask)
        for point, value in enumerate(quartic_table)
    ]

    record = json.loads((root / 'six_bound_certificates.json').read_text())['certificates'][102]
    assert record['form_index'] == 102
    assert [record[key] for key in ('a', 'b', 'c', 'd')] == [1, 2, 4, 8]
    triples = record['cycles']
    assert triples == [[1, 2, 4], [1, 2, 8], [1, 2, 12]]
    for triple, value in zip(triples, (1, 0, 1)):
        assert all(derivative(example_table, triple, point) == value for point in range(256))

    second_triple = triples[1]
    complement = record['complements'][1]
    assert complement == [7, 16, 40, 73, 129]
    assert len(set(span_points(second_triple + complement))) == 256
    # Fourth derivatives of the quartic give the alternating four-form.
    assert all(derivative(quartic_table, second_triple + [1 << j], 0) == 0 for j in range(8))
    assert all(derivative(quartic_table, directions, 0) == 0
               for directions in combinations(complement, 4))

    restriction = [quartic_table[point] for point in span_points(complement)]
    assert len(restriction) == 32
    degree = anf_degree(restriction, len(complement))
    weight = sum(restriction)
    assert degree == 3 and weight == 8
    point = complement[0] ^ complement[1] ^ complement[2]
    assert point == 63 and quartic_table[point] == 1

    print('Index 102 in catalogue coordinates: third derivatives 1, 0, 1 on all 256 inputs.')
    print('Second complement verified: full basis, zero contraction, and alternating four-form zero on W^4.')
    print(f'Quartic restriction on 32 points: ANF degree {degree}, weight {weight}, T_102({point}) = 1.')


if __name__ == '__main__':
    main()
