"""One Chebyshev correction of Taylor, exact rounded coefficients.
Classical datapath only; no quantum gate-cost claim.
"""
from normalized_horner import *
from functools import lru_cache

@lru_cache(None)
def cheb(r):
    if r==0:return (1,)
    if r==1:return (0,1)
    a,b=cheb(r-1),cheb(r-2)
    return tuple((2*a[i-1] if i else 0)-(b[i] if i<len(b) else 0) for i in range(r+1))

def bincoef(l):return Fraction((-1)**l*comb(2*l,l),4**l)

def coefficient_cheb(p,k,i,l,d,B):
    A=(1<<(k+1))+2*i+1;r=d+1
    rational=bincoef(l)/A**l-bincoef(r)*Fraction(cheb(r)[l],2**(r-1)*A**r)
    n=((1<<B)*rational.numerator)**2*(1<<(k+1));den=rational.denominator**2*A*(1<<p)
    q=isqrt(n//den);q+=4*n>=den*(2*q+1)**2
    return -q if rational<0 else q

def cheb_bound(k,d,B):
    r=d+1;rho=Fraction(1,(1<<(k+1))+1)
    trunc=(1+rho)*(abs(bincoef(r))*rho**r/2**(r-1)+abs(bincoef(r+1))*rho**(r+1)/(1-rho))
    return D*(trunc+Fraction(2*d+1,1<<B))

def verify_cheb(k,d,B):
    T=np.array([[[coefficient_cheb(p,k,i,l,d,B) for l in range(d+1)] for i in range(1<<k)] for p in (0,1)],dtype=np.int64)
    worst=0.;wx=0;bad=0;r=W-1-k;den=1<<(r-1)
    for j in range(W):
        x=np.arange(1<<j,min((1<<(j+1))-1,N)+1,dtype=np.int64)
        y=x<<(W-1-j);i=(y-(1<<(W-1)))>>r;s=(y&((1<<r)-1))-den
        c=T[j%2,i];v=c[:,d].copy()
        for l in range(d-1,-1,-1):v=(v*s+den//2)//den+c[:,l]
        phase=v.astype(np.float64)/(1<<(B+j//2)); f=1/np.sqrt(x)
        e=np.abs(phase-f);e=np.minimum(e,1-e);ratio=e*D/f
        ind=int(np.argmax(ratio));w=float(ratio[ind]);bad+=int(np.sum(ratio>1))
        if w>worst:worst=w;wx=int(x[ind])
    widths=[int(np.max(np.abs(T[:,:,l]))).bit_length() for l in range(d+1)]
    return dict(degree=d,prefix_bits=k,B=B,rows=2*(1<<k),coefficient_widths=widths,certified_ratio_upper=float(cheb_bound(k,d,B)),actual_ratio=worst,worst_x=wx,bad=bad,valid_inputs=N)
if __name__=='__main__':
    for d in range(2,7):
        for B in (28,29,30):
            k=next((k for k in range(1,16) if cheb_bound(k,d,B)<1),None)
            if k is None:continue
            row=verify_cheb(k,d,B);assert row['bad']==0;print(json.dumps(row),flush=True)
