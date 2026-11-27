"""Independent determinant verification of the 998 three-cycle witnesses.
Does not import the exterior-product/search implementation.
The exhaustiveness of the published GL(8,2) form list is an imported theorem.
"""
from pathlib import Path
from itertools import combinations
import json,hashlib

root=Path(__file__).resolve().parent
data=(root/'class-rm48h-rep.txt').read_text()
lines=data.splitlines()
forms=[];fix=[]
for line in lines:
    if line.startswith('Q='):
        forms.append([tuple(int(c)-1 for c in t) for t in line[2:].split('+') if t])
    if line.startswith('Fix='):fix.append(int(line[4:]))
certs=json.loads((root/'six_bound_certificates.json').read_text())
assert certs['all_998_certified'] and len(forms)==len(certs['certificates'])==998
gl8=1
for i in range(8):gl8*=256-(1<<i)
orbit_sum=sum(gl8//s for s in fix)
assert all(gl8%s==0 for s in fix)
assert orbit_sum==(1<<70)-1

def rank(rows,n=8):
    rows=list(rows);r=0
    for col in range(n):
        p=next((j for j in range(r,len(rows)) if rows[j]>>col&1),None)
        if p is None:continue
        rows[r],rows[p]=rows[p],rows[r]
        for j in range(r+1,len(rows)):
            if rows[j]>>col&1:rows[j]^=rows[r]
        r+=1
    return r

def top_value(terms,vs):
    total=0
    for term in terms:
        matrix=[sum(((v>>i)&1)<<j for j,i in enumerate(term)) for v in vs]
        total^=int(rank(matrix,4)==4)
    return total

def third_difference(table,C):
    value=0
    for t in range(8):
        point=0
        for j,c in enumerate(C):
            if t>>j&1:point^=c
        value^=table[point]
    return value

masks4=[sum(1<<i for i in s) for s in combinations(range(8),4)]
lower_masks=[m for m in range(256) if m.bit_count()<=3]
assert len(lower_masks)==93
checked=0
for index,cert in enumerate(certs['certificates']):
    assert cert['form_index']==index
    terms=forms[index]
    encoded=sum(1<<masks4.index(sum(1<<j for j in term)) for term in terms)
    assert encoded==int(cert['T_hex'],16)
    a,b,c,d=(cert[k] for k in ['a','b','c','d'])
    assert rank([a,b,c,d])==4
    assert cert['cycles']==[[a,b,c],[a,b,d],[a,b,c^d]]
    for C,W in zip(cert['cycles'],cert['complements']):
        assert len(W)==5 and rank(C+W)==8
        assert all(top_value(terms,C+[1<<i])==0 for i in range(8))
        assert all(top_value(terms,list(q))==0 for q in combinations(W,4))
    masks=[sum(1<<j for j in term) for term in terms]
    table=[sum(x&m==m for m in masks)%2 for x in range(256)]
    assert sum(third_difference(table,C) for C in cert['cycles'])%2==0
    # All 93 independent lower-degree ANF directions preserve the relation.
    for m in lower_masks:
        q=[int(x&m==m) for x in range(256)]
        assert sum(third_difference(q,C) for C in cert['cycles'])%2==0
    checked+=1
result={'all_998_witnesses_verified':checked==998,'determinants_used_instead_of_exterior_product':True,
        'all_93_lower_degree_basis_directions_verified_for_each_form':True,
        'published_orbit_size_sum':str(orbit_sum),'expected_nonzero_forms':str((1<<70)-1),
        'orbit_sum_is_consistency_check_not_independent_classification_proof':True,
        'imported_theorems':['exhaustive GL(8,2) classification of quartic leading forms',
                             'all six-variable cubics are sums of two bent functions'],
        'universal_eight_variable_quartic_upper_bound':6,
        'data_sha256':hashlib.sha256(data.encode()).hexdigest()}
(root/'six_bound_independent_check.json').write_text(json.dumps(result,indent=2))
print(result)
