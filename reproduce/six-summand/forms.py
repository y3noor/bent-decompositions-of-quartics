"""Exact exterior products over F2; vector bits use the original basis."""
from itertools import combinations

MASKS={k:[sum(1<<i for i in c) for c in combinations(range(8),k)] for k in range(1,6)}
INDEX={k:{m:i for i,m in enumerate(ms)} for k,ms in MASKS.items()}

def wedge_vector(p,k,v):
    result=0
    while p:
        low=p&-p;j=low.bit_length()-1;m=MASKS[k][j];p^=low
        allowed=v&~m
        while allowed:
            bit=allowed&-allowed;allowed^=bit
            result^=1<<INDEX[k+1][m|bit]
    return result

def plucker(vs):
    p=vs[0]
    for k,v in enumerate(vs[1:],1):p=wedge_vector(p,k,v)
    return p

def evaluate(T,vs):return (T&plucker(vs)).bit_count()&1

def rank(vs):
    piv={}
    for v in vs:
        while v:
            j=v.bit_length()-1
            if j in piv:v^=piv[j]
            else:piv[j]=v;break
    return len(piv)

def kernel(rows):
    rows=list(rows);piv=[];r=0
    for c in range(8):
        q=next((i for i in range(r,len(rows)) if rows[i]>>c&1),None)
        if q is None:continue
        rows[r],rows[q]=rows[q],rows[r]
        for i in range(len(rows)):
            if i!=r and rows[i]>>c&1:rows[i]^=rows[r]
        piv.append(c);r+=1
    return [(1<<c)^sum(((rows[i]>>c)&1)<<p for i,p in enumerate(piv)) for c in range(8) if c not in piv]

def extension(vs):
    result=list(vs)
    for i in range(8):
        if rank(result+[1<<i])>len(result):result.append(1<<i)
    assert len(result)==8
    return result[len(vs):]

def restrict_zero(T,vs):
    return all(evaluate(T,list(c))==0 for c in combinations(vs,4))

def truth(masks,n=8):return [sum(x&m==m for m in masks)&1 for x in range(1<<n)]

def map_point(basis,x):
    result=0
    for i,b in enumerate(basis):
        if x>>i&1:result^=b
    return result

def anf(table):
    a=list(table);n=(len(a)-1).bit_length()
    for bit in range(n):
        for m in range(1<<n):
            if m>>bit&1:a[m]^=a[m^(1<<bit)]
    return [m for m,v in enumerate(a) if v]

def walsh(table):
    a=[1-2*v for v in table];s=1
    while s<len(a):
        for i in range(0,len(a),2*s):
            for j in range(i,i+s):
                x,y=a[j],a[j+s];a[j],a[j+s]=x+y,x-y
        s*=2
    return a

def number(table):return sum(v<<i for i,v in enumerate(table))
