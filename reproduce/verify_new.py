from pathlib import Path
import json
from re import findall

def span(basis):
    out = [0]
    for coordinate in basis:
        out += [x ^ coordinate for x in out]
    return out

def evaluate(masks, point):
    return sum(point & m == m for m in masks) % 2

def truth(masks, dimension):
    return sum(evaluate(masks, x) << x for x in range(1 << dimension))

def bit(table, x):
    return table >> x & 1

def walsh(values):
    size = len(values)
    values = list(values)
    step = 1
    while step < size:
        for left in range(0, size, 2 * step):
            for i in range(left, left + step):
                a, b = values[i], values[i + step]
                values[i], values[i + step] = a + b, a - b
        step *= 2
    return values

def bent(table, dimension):
    return all(abs(t) == 1 << (dimension // 2)
               for t in walsh([1 - 2 * bit(table, i) for i in range(1 << dimension)]))

def anf(table, dimension):
    c = [bit(table, i) for i in range(1 << dimension)]
    for j in range(dimension):
        for i in range(1 << dimension):
            if i >> j & 1:
                c[i] ^= c[i ^ (1 << j)]
    return {i for i, v in enumerate(c) if v}

def remap(table, images):
    return sum(bit(table, x) << i for i, x in enumerate(images))

permutation_anf = [
    [0, 1, 4, 5, 7, 8], [0, 2, 4, 5, 8, 10, 11],
    [0, 1, 3, 5, 8, 9], [1, 8, 10, 12]
]
permutation = [sum(evaluate(part, x) << i for i, part in enumerate(permutation_anf))
               for x in range(16)]
assert sorted(permutation) == list(range(16))
for constant in (0, 1):
    adapter = sum((((x & 15) & permutation[x >> 4]).bit_count() % 2
                  ^ constant * ((x >> 4) & (x >> 5) & 1)) << x for x in range(256))
    assert bent(adapter, 8)
    monomials = anf(adapter, 8)
    assert {m ^ 48 for m in monomials if m & 48 == 48} == (
        {65, 130, 4, 0} if constant else {65, 130, 4})
    assert {m for m in monomials if m.bit_count() >= 4} == {113, 178}

paper_root = Path(__file__).resolve().parent.parent
printed_sparse = [int(word, 16) for word in findall(
    r"[0-9a-f]{64}", (paper_root / "sparse-certificates.tex").read_text()
)]
assert len(printed_sparse) == 6
sparse = {value: printed_sparse[3*value:3*value+3] for value in (0, 1)}
for constant, (g0, g1, g2) in sparse.items():
    cofactor = truth([3, 12, 48] + ([0] if constant else []), 6)
    assert g0 ^ g1 ^ g2 == cofactor << 192
    assert cofactor.bit_count() == (36 if constant else 28)

def check_direct_walsh(tables):
    for table in tables:
        assert all(abs(sum((-1)**(bit(table, x) ^ ((x & w).bit_count() % 2))
                           for x in range(256))) == 16 for w in range(256))

check_direct_walsh(printed_sparse)

# Compare the printed permutation table with the computed map.
values_text = (paper_root / "adapter-values.tex").read_text()
assert [int(s) for s in findall(r"\d+", values_text)] == permutation

def rank(rows):
    pivots = {}
    for row in rows:
        while row:
            pivot = row.bit_length()
            if pivot not in pivots:
                pivots[pivot] = row
                break
            row ^= pivots[pivot]
    return len(pivots)

# Catalogue index 102 in the coordinate order
# y1, y3, x0, x1, u, v, y2, y4 used by the adapter.
witnesses = json.loads((Path(__file__).resolve().parent /
    'contraction-ranks/rank_four_audit.json').read_text())
example = next(e for e in witnesses['positive_witnesses'] if e['index']==102)
assert example['basis']==[1,2,16,32,64,128,4,8] and example['contraction_rank']==4
basis = [1,16,2,64,4,8,128,32]
assert rank(basis)==8
quartic = remap(truth(example['quartic_masks_original'],8), span(basis))
assert anf(quartic,8)=={113,178,86,156,212,46,228}
target = quartic ^ truth([52],8)  # Add uv x0.
adapter = sum((((point & 15) & permutation[point >> 4]).bit_count()%2
               ^ ((point >> 4) & (point >> 5) & 1)) << point
              for point in range(256))
check_direct_walsh([adapter])
remainder = anf(target ^ adapter,8)
assert {monomial for monomial in remainder if monomial & 48 == 48} == {48}
assert all((monomial & ~48).bit_count() <= 3 for monomial in remainder)
print("Rank-four example 102: displayed quartic verified, adapter bent, remainder uv cofactor 1.")

# Check the smallest case of the selector lift, for both cofactor constants.
def inner_product(a,b):
    return (a&b).bit_count() % 2

quadratic_carriers = [[1,2,4,8], [2,4,8,3], [3,6,12,11]]
zero_triple = [
    sum(inner_product(image, y) << (x + 16*y)
        for x, image in enumerate(span(rows)) for y in range(16))
    for rows in quadratic_carriers
]
assert all(bent(table,8) for table in zero_triple)
assert zero_triple[0] ^ zero_triple[1] ^ zero_triple[2] == 0
outer_carriers = [[1,2], [2,3], [3,1]]
for constant in (0,1):
    lifted = []
    for j,rows in enumerate(outer_carriers):
        images = span(rows)
        lifted.append(sum(
            (bit(sparse[constant][j] if s==3 else zero_triple[j], z)
             ^ inner_product(images[s], t)) << (z | s<<8 | t<<10)
            for z in range(256) for s in range(4) for t in range(4)))
    expected = sum((bit(truth([3,12,48],6),x&63)^constant) << x
                   for x in range(4096) if (x>>6)&15 == 15)
    assert lifted[0] ^ lifted[1] ^ lifted[2] == expected
    assert all(bent(table,12) for table in lifted)

print("Verified both printed sparse triples and both twelve-variable constructions.")
