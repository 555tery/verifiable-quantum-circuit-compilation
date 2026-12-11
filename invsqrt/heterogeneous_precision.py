"""Certified per-term residual precision for normalized polynomial phase.
Not a quantum circuit or official score. Uses exact rational bounds.
"""
from normalized_horner import *

def choices(k,d,B,margin=Fraction(9,10)):
    r=W-1-k; T=table(k,d,B)
    widths=[int(np.max(np.abs(T[:,:,l]))).bit_length() for l in range(d+1)]
    maxima=[int(np.max(np.abs(T[:,:,l]))) for l in range(d+1)]
    slack=margin-bound(k,d,B)
    if slack<0:return None
    cost=lambda bs:sum(widths[l]*b+(l-1)*b*b for l,b in enumerate(bs,1))
    best=None
    def rec(l,bs,e):
        nonlocal best
        if l>d:
            key=cost(bs)
            if best is None or key<best[0]:best=(key,tuple(bs),e)
            return
        for b in range(r):
            add=Fraction(0) if b==r-1 else Fraction(2*D*l*maxima[l],1<<(B+b+1))
            if e+add<=slack:rec(l+1,bs+[b],e+add)
    rec(1,[],Fraction(0));return (best,widths) if best else None

def verify_direct(k,d,B,bs):
    T=table(k,d,B); worst=0.; wx=0;bad=0; r=W-1-k; den=1<<(r-1)
    for j in range(W):
        x=np.arange(1<<j,min((1<<(j+1))-1,N)+1,dtype=np.int64)
        y=x<<(W-1-j); i=(y-(1<<(W-1)))>>r; s=(y&((1<<r)-1))-den
        c=T[j%2,i];v=c[:,0].copy()
        for l,b in enumerate(bs,1):
            div=1<<(r-1-b); t=(s+div//2)//div if div>1 else s
            assert int(np.max(np.abs(c[:,l])))*(1<<(b*l)) < 1<<63
            v+=c[:,l]*t**l//(1<<(b*l))
        phase=v.astype(np.float64)/(1<<(B+j//2)); f=1/np.sqrt(x)
        e=np.abs(phase-f);e=np.minimum(e,1-e);ratio=e*D/f
        ind=int(np.argmax(ratio));w=float(ratio[ind]);bad+=int(np.sum(ratio>1))
        if w>worst:worst=w;wx=int(x[ind])
    return dict(actual_ratio=worst,worst_x=wx,bad=bad,valid_inputs=N)
if __name__=='__main__':
    for k,d,B in [(7,2,29),(7,2,30),(5,3,29),(5,3,30),(4,4,29),(4,4,30)]:
        got=choices(k,d,B)
        if not got:continue
        (cost,bs,e),widths=got
        full=(W-2-k,)*d
        fullcost=sum(widths[l]*b+(l-1)*b*b for l,b in enumerate(full,1))
        print(json.dumps(dict(k=k,d=d,B=B,bs=bs,full=full,proxy=cost,full_proxy=fullcost,bound=float(bound(k,d,B)+e),**verify_direct(k,d,B,bs))),flush=True)
