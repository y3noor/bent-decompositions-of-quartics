"""Seek exact three-cycle certificates for the 998 published quartic forms.
This bounded search is not itself a proof unless every form has a witness.
"""
from pathlib import Path
import json,random,time,hashlib
from itertools import combinations
from forms import *

root=Path(__file__).resolve().parent
data=(root/'class-rm48h-rep.txt').read_text()
forms=[]
for line in data.splitlines():
    if line.startswith('Q='):
        masks=[sum(1<<(int(c)-1) for c in term) for term in line[2:].split('+') if term]
        assert len(masks)==len(set(masks)) and all(m.bit_count()==4 for m in masks)
        forms.append(sum(1<<INDEX[4][m] for m in masks))
assert len(forms)==998 and len(set(forms))==998

def find_complement(T,C,rng):
    base=extension(C)
    for trial in range(300):
        W=[]
        for b in base:
            v=b
            for c in C:
                if rng.randrange(2):v^=c
            W.append(v)
        if restrict_zero(T,W):return W,trial+1
    return None,None

def certificate(T,index):
    rng=random.Random(20261014+index)
    pairs=list(combinations([1<<i for i in range(8)],2))
    pairs.extend((rng.randrange(1,256),rng.randrange(1,256)) for _ in range(200))
    for a,b in pairs:
        if a==b:continue
        rows=[sum(evaluate(T,[a,b,1<<i,1<<j])<<j for j in range(8)) for i in range(8)]
        R=kernel(rows)
        if len(R)<4:continue
        extra=[]
        for c in R:
            if rank([a,b]+extra+[c])>2+len(extra):extra.append(c)
        choices=list(combinations(extra,2))
        for c,d in choices:
            Cs=[[a,b,c],[a,b,d],[a,b,c^d]];Ws=[];trials=[]
            for C in Cs:
                W,t=find_complement(T,C,rng)
                if W is None:break
                Ws.append(W);trials.append(t)
            if len(Ws)==3:
                return {'form_index':index,'T_hex':hex(T),'a':a,'b':b,'c':c,'d':d,
                        'cycles':Cs,'complements':Ws,'complement_trials':trials}
    return None

start=time.monotonic();results=[];failed=[]
for i,T in enumerate(forms):
    cert=certificate(T,i)
    if cert:results.append(cert)
    else:failed.append(i)
    if (i+1)%50==0 or failed:
        print('Forms checked',i+1,'failures',len(failed),'seconds',round(time.monotonic()-start,1),flush=True)
    if len(failed)>8:break
result={'all_998_certified':len(results)==998,'certified_count':len(results),'failed':failed,
        'classification_source':'https://langevin.univ-tln.fr/project/quartics/',
        'data_url':'https://langevin.univ-tln.fr/project/quartics/class-rm48h-rep.txt',
        'data_sha256':hashlib.sha256(data.encode()).hexdigest(),'certificates':results}
(root/'six_bound_certificates.json').write_text(json.dumps(result,indent=2))
print({k:v for k,v in result.items() if k!='certificates'},flush=True)
