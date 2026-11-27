"""Exhaust all 10795 six-spaces for every published nonzero quartic form."""
from pathlib import Path
from itertools import combinations
import sys,json,time,hashlib
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'six-summand'))
from forms import plucker,INDEX,MASKS

def spaces(n,k):
    for pivots in combinations(range(n),k):
        free=[(i,j) for i,p in enumerate(pivots) for j in range(p+1,n) if j not in pivots]
        for flags in range(1<<len(free)):
            rows=[1<<p for p in pivots]
            for bit,(i,j) in enumerate(free):
                if flags>>bit&1:rows[i]|=1<<j
            yield rows

data=(root.parent/'six-summand/class-rm48h-rep.txt').read_text()
forms=[];ids=[]
for line in data.splitlines():
    if line.startswith('Rnk='):ids.append(int(line.split()[0][4:]))
    if line.startswith('Q='):
        masks=[sum(1<<(int(c)-1) for c in s) for s in line[2:].split('+') if s]
        forms.append(sum(1<<INDEX[4][m] for m in masks))
assert len(forms)==998
start=time.monotonic();all_spaces=[]
for W in spaces(8,6):
    tests=[plucker(list(C)) for C in combinations(W,4)]
    all_spaces.append((W,tests))
assert len(all_spaces)==10795
print('All 10795 RREF six-spaces generated',round(time.monotonic()-start,2),flush=True)
yes=[];no=[]
for i,T in enumerate(forms):
    witness=next((W for W,tests in all_spaces if all((T&test).bit_count()%2==0 for test in tests)),None)
    if witness:yes.append({'index':i,'published_Rnk':ids[i],'T_hex':hex(T),'basis':witness})
    else:no.append({'index':i,'published_Rnk':ids[i],'T_hex':hex(T)})
    if (i+1)%200==0:print('Forms checked',i+1,'positive',len(yes),'seconds',round(time.monotonic()-start,2),flush=True)
result={'nonzero_forms':998,'six_spaces_exhausted_per_negative_form':10795,
        'classes_with_isotropic_six_space':len(yes),'classes_without_isotropic_six_space':len(no),
        'positive_witnesses':yes,'negative_forms':no,
        'data_sha256':hashlib.sha256(data.encode()).hexdigest(),
        'completeness_of_form_classification_is_imported':True}
(root/'isotropic_six_audit.json').write_text(json.dumps(result,indent=2))
print({k:v for k,v in result.items() if k not in ['positive_witnesses','negative_forms']},flush=True)
