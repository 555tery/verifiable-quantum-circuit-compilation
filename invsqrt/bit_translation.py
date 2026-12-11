"""Multiply-free triangular polynomial evaluator. Classical model, not KMX."""
from adaptive_cheb import *

def center_rat(k,i,l,d):
    A=2**(k+1)+2*i+1;r=d+1
    return bincoef(l)/A**l-bincoef(r)*F(cheb(r)[l],2**(r-1)*A**r)

def left_coefficient(p,k,i,l,d,B):
    A=2**(k+1)+2*i+1
    v=sum((F(comb(j,l)*(-1)**(j-l))*center_rat(k,i,j,d) for j in range(l,d+1)),F(0))
    n=(2**B*v.numerator)**2*2**(k+1);den=v.denominator**2*A*2**p
    a=isqrt(n//den);a+=4*n>=den*(2*a+1)**2
    return -a if v<0 else a

def rounding_weight(d,r):
    e=F(2**(d+1)-1)
    for i in range(1,r+1):
        tail=F(1,2**(i-1))
        for l in range(d):
            for j in range(l+1,d+1):
                shift=(i-1)*(j-l)
                if comb(j,l)%(2**shift):e+=tail**l
    return e

def translation_bound(p,k,i,d,B):
    A=2**(k+1)+2*i+1;r=d+1;rho=F(1,A)
    trunc=(1+rho)*(abs(bincoef(r))*rho**r/2**(r-1)+abs(bincoef(r+1))*rho**(r+1)/(1-rho))
    endpoint=F(2**p*(2**k+i+1),2**k);z=endpoint*2**48
    root=F(isqrt(z.numerator//z.denominator)+1,2**24)
    return D*(trunc+root*rounding_weight(d,W-1-k)/2**(B+1))

def verify_translation(d,k,B):
    bound_=max(translation_bound(p,k,i,d,B) for p in (0,1) for i in range(2**k));assert bound_<F(9,10),float(bound_)
    T=np.array([[[left_coefficient(p,k,i,l,d,B) for l in range(d+1)] for i in range(2**k)] for p in (0,1)],dtype=np.int64)
    r=W-1-k;wmax=[int(np.max(np.abs(T[:,:,l]))) for l in range(d+1)]
    active=set();worst=0.;wx=0;bad=0;count=0
    for e in range(W):
        x=np.arange(1<<e,min((1<<(e+1))-1,N)+1,dtype=np.int64)
        y=x<<(W-1-e);h=y-(1<<(W-1));a=h>>r;z=h&((1<<r)-1);q=T[e%2,a].copy()
        for i in range(1,r+1):
            b=(z>>(r-i))&1
            if not np.any(b):continue
            for l in range(d):
                for j in range(l+1,d+1):
                    shift=(i-1)*(j-l);mult=comb(j,l)
                    assert int(np.max(np.abs(q[:,j])))*mult < 2**61
                    raw=mult*q[:,j]
                    if shift==0:v=raw
                    elif shift>=62:continue
                    else:v=(raw+(1<<(shift-1)))>>shift
                    v=v*b
                    if np.any(v):active.add((i,l,j))
                    q[:,l]+=v
                wmax[l]=max(wmax[l],int(np.max(np.abs(q[:,l]))))
        phase=q[:,0].astype(np.float64)/(1<<(B+e//2));f=1/np.sqrt(x)
        err=np.abs(phase-f);err=np.minimum(err,1-err);ratio=err*D/f
        ind=int(np.argmax(ratio));w=float(ratio[ind]);bad+=int(np.sum(ratio>1));count+=len(x)
        if w>worst:worst=w;wx=int(x[ind])
    assert count==N and bad==0
    return dict(degree=d,k=k,B=B,rows=2**(k+1),residual_bits=r,certified_ratio=float(bound_),observed_ratio=worst,worst_x=wx,bad=bad,valid_inputs=count,active_shift_add_types=len(active),total_shift_add_types=r*d*(d+1)//2,observed_coefficient_magnitude_bits=[x.bit_length() for x in wmax])
if __name__=='__main__':
    for d,k in [(2,6),(3,4),(4,3)]:
        for B in range(28,36):
            if max(translation_bound(p,k,i,d,B) for p in (0,1) for i in range(2**k))<F(9,10):break
        print(json.dumps(verify_translation(d,k,B)),flush=True)
