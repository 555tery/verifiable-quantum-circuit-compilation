"""Adaptive dyadic Chebyshev certificate; classical datapath only."""
from fractions import Fraction as F
from math import comb,isqrt
from functools import lru_cache
import json
import numpy as np
D=2**24; W=22; N=3133452
@lru_cache(None)
def cheb(r):
    if r==0:return (1,)
    if r==1:return (0,1)
    a,b=cheb(r-1),cheb(r-2)
    return tuple((2*a[i-1] if i else 0)-(b[i] if i<len(b) else 0) for i in range(r+1))
def bincoef(l):return F((-1)**l*comb(2*l,l),4**l)
def bound(p,k,i,d,B):
    A=2**(k+1)+2*i+1; r=d+1;rho=F(1,A)
    trunc=(1+rho)*(abs(bincoef(r))*rho**r/2**(r-1)+abs(bincoef(r+1))*rho**(r+1)/(1-rho))
    endpoint=F(2**p*(2**k+i+1),2**k)
    z=endpoint*2**48
    root=F(isqrt(z.numerator//z.denominator)+1,2**24)
    return D*(trunc+root*F(2*d+1,2**(B+1)))
def coef(p,k,i,l,d,B):
    A=2**(k+1)+2*i+1;r=d+1
    q=bincoef(l)/A**l-bincoef(r)*F(cheb(r)[l],2**(r-1)*A**r)
    n=(2**B*q.numerator)**2*2**(k+1);den=q.denominator**2*A*2**p
    a=isqrt(n//den);a+=4*n>=den*(2*a+1)**2
    return -a if q<0 else a
def partition(p,d,B,margin):
    leaves=[]
    def visit(k,i):
        b=bound(p,k,i,d,B)
        if b<=margin:leaves.append((k,i,b));return
        assert k<20
        visit(k+1,2*i);visit(k+1,2*i+1)
    visit(0,0);return leaves

def verify(d,B,margin=F(9,10)):
    parts=[partition(p,d,B,margin) for p in (0,1)]
    K=max(k for leaves in parts for k,i,b in leaves)
    # Finest-prefix table for classical testing, not proposed circuit storage.
    tables=[]
    for p,leaves in enumerate(parts):
        t=np.zeros((2**K,d+3),dtype=np.int64)
        for k,i,b in leaves:
            lo=i*2**(K-k);hi=(i+1)*2**(K-k)
            t[lo:hi]=[k,i]+[coef(p,k,i,l,d,B) for l in range(d+1)]
        tables.append(t)
    worst=0.;wx=0;bad=0;count=0
    for j in range(W):
        x=np.arange(1<<j,min((1<<(j+1))-1,N)+1,dtype=np.int64)
        y=x<<(W-1-j);h=y-(1<<(W-1));a=tables[j%2][h>>(W-1-K)]
        r=W-1-a[:,0];den=1<<(r-1);s=(h&((1<<r)-1))-den
        v=a[:,d+2].copy()
        for l in range(d-1,-1,-1):v=(v*s+den//2)//den+a[:,l+2]
        phase=v.astype(np.float64)/(1<<(B+j//2));f=1/np.sqrt(x)
        e=np.abs(phase-f);e=np.minimum(e,1-e);ratio=e*D/f
        ind=int(np.argmax(ratio));w=float(ratio[ind]);bad+=int(np.sum(ratio>1));count+=len(x)
        if w>worst:worst=w;wx=int(x[ind])
    assert count==N and bad==0
    return dict(degree=d,B=B,margin=float(margin),rows=sum(map(len,parts)),rows_by_parity=list(map(len,parts)),depths=[sorted(set(k for k,i,b in a)) for a in parts],max_certified_ratio=float(max(b for a in parts for k,i,b in a)),max_observed_ratio=worst,worst_x=wx,bad=bad,valid_inputs=count)
if __name__=='__main__':
    for d in (2,3,4,5,6):
        for B in (28,29,30):print(json.dumps(verify(d,B)),flush=True)
