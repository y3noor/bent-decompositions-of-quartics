"""Independent left-nullspace check of every failed low-rank split."""
from pathlib import Path
from itertools import combinations
import json,sys
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'six-summand'))
from forms import plucker

def kernel(rows,n):
    rows=list(rows);piv=[];r=0
    for c in range(n):
        j=next((j for j in range(r,len(rows)) if rows[j]>>c&1),None)
        if j is None:continue
        rows[r],rows[j]=rows[j],rows[r]
        for j in range(len(rows)):
            if j!=r and rows[j]>>c&1:rows[j]^=rows[r]
        piv.append(c);r+=1
    return [(1<<c)^sum(((rows[j]>>c)&1)<<p for j,p in enumerate(piv))
            for c in range(n) if c not in piv]
def rank(vs,n=8):return n-len(kernel(vs,n))
def two_spaces(n):
    for i,j in combinations(range(n),2):
        positions=[(0,k) for k in range(i+1,n) if k!=j]+[(1,k) for k in range(j+1,n)]
        for bits in range(1<<len(positions)):
            a,b=1<<i,1<<j
            for k,(which,col) in enumerate(positions):
                if bits>>k&1:
                    if which:b|=1<<col
                    else:a|=1<<col
            yield a,b
ps6=list(combinations(range(6),2))
low={0}
for a in range(1,64):
    for b in range(a+1,64):
        low.add(sum((((a>>i&1)&(b>>j&1))^((a>>j&1)&(b>>i&1)))<<k
                    for k,(i,j) in enumerate(ps6)))
assert len(low)==652
allW=[]
for a,b in two_spaces(8):
    W=kernel([a,b],8)
    allW.append((W,[plucker(c) for c in combinations(W,4)]))
assert len(allW)==10795
audit=json.loads((root/'rank_two_audit.json').read_text())
prior=json.loads((root.parent/'isotropic-spaces/isotropic_six_audit.json').read_text())
byindex={e['index']:e for e in prior['positive_witnesses']}
examined=0
for idx in audit['negative_indices']:
    T=int(byindex[idx]['T_hex'],16)
    for W,tests in allW:
        if any((T&p).bit_count()&1 for p in tests):continue
        examined+=1;basis=W[:]
        for i in range(8):
            if rank(basis+[1<<i])>len(basis):basis.append(1<<i)
        u,v=basis[6:];pairs=list(combinations(W,2))
        ev=lambda vs:(T&plucker(vs)).bit_count()&1
        base=sum(ev([u,v,a,b])<<i for i,(a,b) in enumerate(pairs))
        cols=[sum(ev([w,v,a,b])<<i for i,(a,b) in enumerate(pairs)) for w in W]
        cols += [sum(ev([u,w,a,b])<<i for i,(a,b) in enumerate(pairs)) for w in W]
        constraints=kernel(cols,15)
        assert all(any(((base^target)&r).bit_count()&1 for r in constraints) for target in low)
out={'negative_classes':16,'all_six_spaces_per_class':10795,
     'isotropic_spaces_checked':examined,'rank_at_most_two_candidates_each':652,
     'alternative_enumeration_by_annihilator_two_spaces':True,
     'alternative_solvability_check_by_left_nullspace':True,
     'no_negative_class_has_low_rank_split':True}
(root/'negative_audit_independent_check.json').write_text(json.dumps(out,indent=2));print(out)
