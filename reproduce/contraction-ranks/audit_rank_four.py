"""Minimum attainable contraction rank in the sixteen remaining iso classes."""
from pathlib import Path
from itertools import combinations
import runpy,json,sys
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'six-summand'))
from forms import rank,plucker,extension,evaluate,MASKS
# Load definitions without rerunning the lower-rank audit.
namespace={'__file__':str(root/'audit_rank_two.py')}
source=(root/'audit_rank_two.py').read_text().split('audit=json.loads')[0]
exec(compile(source,str(root/'audit_rank_two.py'),'exec'),namespace)
spaces=namespace['spaces'];solver=namespace['solver'];pairs6=namespace['pairs6']
def brank(t):
    return rank([sum(((t>>i)&1)<<(b if a==j else a)
                     for i,(a,b) in enumerate(pairs6) if j in (a,b)) for j in range(6)])
targets=[t for t in range(1<<15) if brank(t)==4]
audit=json.loads((root/'rank_two_audit.json').read_text())
prior=json.loads((root.parent/'isotropic-spaces/isotropic_six_audit.json').read_text())
byindex={e['index']:e for e in prior['positive_witnesses']}
allW=[(w,[plucker(c) for c in combinations(w,4)]) for w in spaces(8,6)]
out=[]
for idx in audit['negative_indices']:
    e=byindex[idx];T=int(e['T_hex'],16);found=None
    for W,ps in allW:
        if any((T&p).bit_count()&1 for p in ps):continue
        u,v=extension(W);pairs=list(combinations(W,2))
        b=sum(evaluate(T,[u,v,a,c])<<i for i,(a,c) in enumerate(pairs))
        cols=[sum(evaluate(T,[w,v,a,c])<<i for i,(a,c) in enumerate(pairs)) for w in W]
        cols += [sum(evaluate(T,[u,w,a,c])<<i for i,(a,c) in enumerate(pairs)) for w in W]
        solve=solver(cols)
        for target in targets:
            s=solve(b^target)
            if s is None:continue
            U=u;V=v
            for i,w in enumerate(W):
                if s>>i&1:U^=w
                if s>>(i+6)&1:V^=w
            basis=W+[U,V];assert rank(basis)==8
            found={'index':idx,'basis':basis,'contraction_rank':4,
                   'T_hex':e['T_hex'],
                   'quartic_masks_original':[m for i,m in enumerate(MASKS[4]) if T>>i&1]}
            break
        if found:break
    if not found:raise RuntimeError(('No rank-four split',idx))
    out.append(found)
(root/'rank_four_audit.json').write_text(json.dumps({'classes':len(out),'positive_witnesses':out},indent=2))
print({'remaining_isotropic_classes':len(out),'all_have_rank_four_split':True})
