"""Exact low-rank complement audit, including all six-spaces on failures."""
from pathlib import Path
from itertools import combinations
import sys,json,time
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'six-summand'))
from forms import plucker,rank,extension,evaluate,MASKS

def spaces(n,k):
    for piv in combinations(range(n),k):
        free=[(i,j) for i,p in enumerate(piv) for j in range(p+1,n) if j not in piv]
        for flag in range(1<<len(free)):
            rows=[1<<p for p in piv]
            for b,(i,j) in enumerate(free):
                if flag>>b&1:rows[i]|=1<<j
            yield rows

pairs6=list(combinations(range(6),2))
low=[0]
for a,b in spaces(6,2):
    low.append(sum((((a>>i&1)*(b>>j&1))^((a>>j&1)*(b>>i&1)))<<t
                   for t,(i,j) in enumerate(pairs6)))
assert len(low)==652 and len(set(low))==652

def solver(columns):
    piv={}
    for i,c in enumerate(columns):
        w=1<<i
        while c:
            k=c.bit_length()-1
            if k in piv:c^=piv[k][0];w^=piv[k][1]
            else:piv[k]=(c,w);break
    def solve(target):
        w=0
        while target:
            k=target.bit_length()-1
            if k not in piv:return None
            c,z=piv[k];target^=c;w^=z
        return w
    return solve

def test(T,W):
    u,v=extension(W);pairs=list(combinations(W,2))
    base=sum(evaluate(T,[u,v,a,b])<<i for i,(a,b) in enumerate(pairs))
    cols=[sum(evaluate(T,[w,v,a,b])<<i for i,(a,b) in enumerate(pairs)) for w in W]
    cols += [sum(evaluate(T,[u,w,a,b])<<i for i,(a,b) in enumerate(pairs)) for w in W]
    solve=solver(cols)
    for wanted in low:
        shift=solve(base^wanted)
        if shift is None:continue
        U=u;V=v
        for i,w in enumerate(W):
            if shift>>i&1:U^=w
            if shift>>(6+i)&1:V^=w
        assert rank(W+[U,V])==8
        got=sum(evaluate(T,[U,V,a,b])<<i for i,(a,b) in enumerate(pairs))
        assert got==wanted
        return W+[U,V],wanted
    return None

audit=json.loads((root.parent/'isotropic-spaces/isotropic_six_audit.json').read_text())
allW=None;positive=[];negative=[];selected=0;examined=0;start=time.monotonic()
for num,e in enumerate(audit['positive_witnesses'],1):
    T=int(e['T_hex'],16);W=e['basis'];res=test(T,W);examined+=1
    if res:selected+=1
    else:
        if allW is None:allW=[(w,[plucker(c) for c in combinations(w,4)]) for w in spaces(8,6)]
        for w,ps in allW:
            if w==W or any((T&p).bit_count()&1 for p in ps):continue
            examined+=1;res=test(T,w)
            if res:break
    if res:
        basis,contraction=res
        top=[sum(1<<i for i in c) for c in combinations(range(8),4)
             if evaluate(T,[basis[i] for i in c])]
        positive.append({'index':e['index'],'T_hex':e['T_hex'],'basis':basis,
                         'contraction_rank':0 if not contraction else 2,
                         'quartic_masks_transformed':top,
                         'quartic_masks_original':[m for i,m in enumerate(MASKS[4]) if T>>i&1]})
    else:negative.append(e['index'])
    if num%100==0:print({'forms':num,'positive':len(positive),'seconds':round(time.monotonic()-start,2)},flush=True)
result={'isotropic_forms':505,'selected_space_successes':selected,
        'all_space_successes':len(positive),'negative_indices':negative,
        'isotropic_spaces_examined':examined,'rank_zero_or_two_candidates':652,
        'positive_witnesses':positive,'all_six_spaces':10795,
        'published_form_completeness_imported':True}
(root/'rank_two_audit.json').write_text(json.dumps(result,indent=2))
print({k:v for k,v in result.items() if k!='positive_witnesses'},flush=True)
