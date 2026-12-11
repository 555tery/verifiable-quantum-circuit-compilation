"""INV-008: heterogeneous triangular translation and split constant phase.
Classical datapath, not a complete KMX circuit. Exact rational error bounds.
Run from repo root: python invsqrt/hetero_translation.py
"""
from bit_translation import *
from functools import lru_cache

def error_bound(d,r,B):
    e=sum((F(2**l,2**(B[l]+1)) for l in range(d+1)),F(0))
    for i in range(1,r+1):
        for l in range(d):
            for j in range(l+1,d+1):
                s=(i-1)*(j-l)+B[j]-B[l]
                if s>0 and comb(j,l)%2**s:
                    e+=F(1,2**(B[l]+1+(i-1)*l))
    return e

def components(p,k,i,d):
    A=2**(k+1)+2*i+1;r=d+1;rho=F(1,A)
    t=(1+rho)*(abs(bincoef(r))*rho**r/2**(r-1)+abs(bincoef(r+1))*rho**(r+1)/(1-rho))
    z=F(2**p*(2**k+i+1),2**k)*2**48
    return t,F(isqrt(z.numerator//z.denominator)+1,2**24)

def search(d,k):
    budget=min((F(9,10)/D-t)/root for p in (0,1) for i in range(2**k) for t,root in [components(p,k,i,d)])
    assert budget>0
    lo=[next(b for b in range(15,36) if F(2**l,2**(b+1))<budget) for l in range(d+1)]
    @lru_cache(None)
    def part(l,bl,bj,j):
        return sum((F(1,2**(bl+1+(i-1)*l)) for i in range(1,W-k) if (s:=(i-1)*(j-l)+bj-bl)>0 and comb(j,l)%2**s),F(0))
    def rec(B,E,remain):
        l=len(B)
        if l==d+1:
            if remain==0:yield tuple(B)
            return
        for b in range(lo[l],min(35,remain-sum(lo[l+1:]))+1):
            e=E+F(2**l,2**(b+1))+sum((part(j,B[j],b,l) for j in range(l)),F(0))
            if e<budget:yield from rec(B+[b],e,remain-b)
    for total in range(sum(lo),36*(d+1)):
        cand=list(rec([],F(0),total))
        if cand:return min(cand,key=lambda B:error_bound(d,W-1-k,B))
    raise ValueError("no feasible scales")

def verify(d,k,B,split):
    E=error_bound(d,W-1-k,B)
    cert=max(D*(t+root*E) for p in (0,1) for i in range(2**k) for t,root in [components(p,k,i,d)])
    assert cert<F(9,10)
    T=np.array([[[left_coefficient(p,k,i,l,d,B[l]) for l in range(d+1)] for i in range(2**k)] for p in (0,1)],dtype=np.int64)
    r=W-1-k
    wmax=[int(np.max(np.abs(T[:,:,l]))) for l in range(d+1)]
    if split:wmax[0]=0
    active=set();worst=0.;wx=0;bad=0;count=0
    for e in range(W):
        x=np.arange(1<<e,min((1<<(e+1))-1,N)+1,dtype=np.int64)
        h=(x<<(W-1-e))-(1<<(W-1));a=h>>r;z=h&((1<<r)-1)
        q=T[e%2,a].copy()
        base=q[:,0].copy() if split else 0
        if split:q[:,0]=0
        for i in range(1,r+1):
            b=(z>>(r-i))&1
            if not np.any(b):continue
            for l in range(d):
                for j in range(l+1,d+1):
                    s=(i-1)*(j-l)+B[j]-B[l]
                    assert int(np.max(np.abs(q[:,j])))*comb(j,l)*2**max(0,-s)<2**61
                    raw=comb(j,l)*q[:,j]
                    if s<=0:v=raw<<(-s)
                    elif s>=62:continue
                    else:v=(raw+(1<<(s-1)))>>s
                    v=v*b
                    if np.any(v):active.add((i,l,j))
                    q[:,l]+=v
                    wmax[l]=max(wmax[l],int(np.max(np.abs(q[:,l]))))
        f=1/np.sqrt(x)
        ratio=np.abs((q[:,0]+base).astype(np.float64)/(1<<(B[0]+e//2))-f)*D/f
        ix=int(np.argmax(ratio));w=float(ratio[ix]);bad+=int(np.sum(ratio>1));count+=len(x)
        if w>worst:worst=w;wx=int(x[ix])
    assert count==N and bad==0
    return dict(degree=d,k=k,scales=B,split=split,certified_ratio=float(cert),observed_ratio=worst,worst_x=wx,bad=bad,count=count,active=len(active),magnitude_bits=[x.bit_length() for x in wmax])

if __name__=='__main__':
    for d,k in [(2,6),(3,4),(4,3)]:
        B=search(d,k)
        full=verify(d,k,B,False);split=verify(d,k,B,True)
        assert full['observed_ratio']==split['observed_ratio']
        for result in (full,split):print(json.dumps(result),flush=True)
