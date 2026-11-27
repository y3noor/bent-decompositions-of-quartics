"""Check the split witnesses, correction tables, and orbit-size sum."""
from pathlib import Path
from itertools import combinations
from math import prod
import json
root=Path(__file__).resolve().parent
def rrank(vs):
    vs=list(vs);r=0
    for i in range(max((v.bit_length() for v in vs),default=0)):
        j=next((j for j in range(r,len(vs)) if vs[j]>>i&1),None)
        if j is None:continue
        vs[r],vs[j]=vs[j],vs[r]
        for j in range(r+1,len(vs)):
            if vs[j]>>i&1:vs[j]^=vs[r]
        r+=1
    return r
def det4(vs,coords):
    return int(rrank([sum(((v>>j)&1)<<i for i,j in enumerate(coords)) for v in vs])==4)
def tau(top,vs):
    return sum(det4(vs,[i for i in range(8) if m>>i&1]) for m in top)&1
def matrixrank(values):
    ps=list(combinations(range(6),2))
    rows=[sum(values[j]<<(b if a==i else a) for j,(a,b) in enumerate(ps) if i in (a,b)) for i in range(6)]
    return rrank(rows)
rank2=json.loads((root/'rank_two_audit.json').read_text())
rank4=json.loads((root/'rank_four_audit.json').read_text())
assert rank2['all_space_successes']==489 and rank4['classes']==16
assert set(e['index'] for e in rank4['positive_witnesses'])==set(rank2['negative_indices'])
assert len(set(e['index'] for e in rank2['positive_witnesses']))==489
catalogue_path = root.parent/'six-summand/class-rm48h-rep.txt'
catalogue_lines = catalogue_path.read_text().splitlines()
catalogue = [
    {sum(1 << (int(i)-1) for i in term) for term in line[2:].split('+') if term}
    for line in catalogue_lines if line.startswith('Q=')
]
assert len(catalogue) == 998
isotropic = json.loads((root.parent/'isotropic-spaces/isotropic_six_audit.json').read_text())
expected = {e['index'] for e in isotropic['positive_witnesses']}
entries = rank2['positive_witnesses'] + rank4['positive_witnesses']
assert len(entries) == len(expected) == 505
assert {e['index'] for e in entries} == expected
stabilizers = [int(line[4:]) for line in catalogue_lines if line.startswith('Fix=')]
group_order = prod(256 - 2**i for i in range(8))
assert len(stabilizers) == len(catalogue)
assert all(group_order % order == 0 for order in stabilizers)
orbit_size = sum(group_order // stabilizers[index] for index in expected)
assert orbit_size == 283141192457989914623
assert sum(group_order // order for order in stabilizers) == 2**70 - 1

checks=0
for e in rank2['positive_witnesses']+rank4['positive_witnesses']:
    W=e['basis'][:6];u,v=e['basis'][6:];top=e['quartic_masks_original']
    assert set(top) == catalogue[e['index']]
    assert rrank(W+[u,v])==8
    assert all(tau(top,list(c))==0 for c in combinations(W,4))
    vals=[tau(top,[u,v,a,b]) for a,b in combinations(W,2)]
    assert matrixrank(vals)==e['contraction_rank']
    checks+=1

switch=[sum(((1<<(1<<bit))-1)<<j for j in range(0,256,2<<bit)) for bit in range(8)]
def shift(f,a):
    for bit,mask in enumerate(switch):
        if a>>bit&1:
            k=1<<bit;f=((f&mask)<<k)|((f>>k)&mask)
    return f
def isbent(f):
    return all((f^shift(f,a)).bit_count()==128 for a in range(1,256))
def truthint(masks):
    return sum((sum(x&m==m for m in masks)&1)<<x for x in range(256))
small=json.loads((root/'three_variable_adapters.json').read_text())
assert len(small)==128 and {int(e['A3_hex'],16) for e in small}=={f for f in range(256) if f.bit_count()%2==0}
for e in small:
    f=int(e['adapter_hex'],16);a=int(e['A3_hex'],16)
    assert isbent(f)
    derivative=f^shift(f,64)^shift(f,128)^shift(f,192)
    expected=sum(((a>>(x&7)&1)^1)<<x for x in range(256))
    assert derivative==expected
out = {'catalogue_bound_split_witnesses': checks,
       'rank_at_most_two': len(rank2['positive_witnesses']),
       'rank_four': len(rank4['positive_witnesses']),
       'nonzero_forms_in_these_orbits': orbit_size,
       'three_variable_adapters_exhausted': len(small)}
(root/'independent_certificate_check.json').write_text(json.dumps(out,indent=2))
print(out)
