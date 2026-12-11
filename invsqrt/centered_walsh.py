"""INV-009: exact interval-centering of pruned Walsh polynomials.
The verifier is independent; every valid x is checked, never a sampled subset.
"""
import argparse, hashlib, json
from walsh_frontier import *

def centered_terms(F,a,m,old,margin,max_anchor):
    L=1<<m
    n=min(L,N-a+1)
    assert n>0
    v=fwht(F[a:a+L])
    # All quantities below use integer units S*L. Reserve the sample-floor
    # error and the rounding of up to L coefficients to multiples of 2^-64.
    slack=1+(L+131071)//131072
    tol=L*np.maximum(0,(F[a:a+n]//D)*margin//100-slack)
    target=F[a:a+n]*L
    baseline=old[0]
    best=baseline
    best_info=dict(anchor_bits=None,retained=len(best))
    def fixed(t):
        t=int(t);s=m-16
        return t<<(-s) if s<=0 else (t+(1<<(s-1)))>>s
    for s in range(min(m,max_anchor)+1):
        H=1<<s;step=L//H
        # Coefficients supported on the high s bits can independently shift
        # the phase on each of the H equal dyadic slices.
        ix=np.flatnonzero(v)
        ix=ix[ix%step!=0]
        ix=ix[np.argsort(-np.abs(v[ix]),kind='stable')]
        def attempt(k):
            arr=np.zeros(L,dtype=np.int64)
            arr[ix[:k]]=v[ix[:k]]
            approx=fwht(arr)[:n]
            residual=target-approx
            offsets=np.zeros(H,dtype=np.int64)
            for h in range(H):
                l=h*step;r=min(n,l+step)
                if l>=r:continue
                lo=int(np.max(residual[l:r]-tol[l:r]))
                hi=int(np.min(residual[l:r]+tol[l:r]))
                # Multiples of H ensure the inverse Walsh transform
                # of the slice constants is exactly integral.
                lo=-((-lo)//H);hi=hi//H
                if lo>hi:return None
                offsets[h]=H*((lo+hi)//2)
            anchor=fwht(offsets)//H
            arr[::step]=anchor
            # Explicit integer certificate for the exact candidate.
            assert np.all(np.abs(target-fwht(arr)[:n])<=tol)
            return {int(i):fixed(arr[i]) for i in np.flatnonzero(arr) if fixed(arr[i])}
        # Search is heuristic (feasibility need not be monotone in k).
        # Only explicit, feasible witnesses can replace the baseline.
        lo=-1;hi=min(len(ix),len(best)-1)
        if hi<0:continue
        candidate=attempt(hi)
        if candidate is None:
            # Search can still improve when a slightly larger trial
            # cancels some anchor terms; cap work conservatively.
            hi=min(len(ix),len(best)+H)
            candidate=attempt(hi)
        if candidate is None:continue
        if len(candidate)<len(best):
            best=candidate;best_info=dict(anchor_bits=s,retained=len(best))
        while hi-lo>1:
            mid=(hi+lo)//2
            candidate=attempt(mid)
            if candidate is None:lo=mid
            else:
                hi=mid
                if len(candidate)<len(best):
                    best=candidate;best_info=dict(anchor_bits=s,retained=len(best))
    return best,best_info

def build(F,penalty,margin,max_anchor):
    # Start with the independently certified original partition. Do not
    # change the input domain or the verifier tolerance.
    initial=plan(F,penalty,95)
    blocks=[];changes=[]
    for a,m,cs,tail,budget in initial:
        new,info=centered_terms(F,a,m,(cs,tail,budget),margin,max_anchor)
        # tail/budget are only used by check() as an assertion. Centered
        # blocks have their own pointwise integer certificate instead.
        blocks.append((a,m,new,0,0))
        changes.append(dict(a=a,m=m,old=len(cs),**info))
    stats=check(F,blocks);assert stats['bad']==0
    c,r,g=compile_walsh(blocks);assert symbolic_check(c,r)
    return c,r,dict(penalty=penalty,margin=margin,anchor_limit=max_anchor,blocks=len(blocks),groups=g,original_support=sum(x['old'] for x in changes),new_support=sum(x['retained'] for x in changes),**c.summary(),**stats,non_clifford_rotations=sum(v[-1]%(U//4)!=0 for v in r),rotations_actual=len(r)),changes

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--penalty',type=int,default=4)
    p.add_argument('--margin',type=int,default=98)
    p.add_argument('--anchor',type=int,default=3)
    p.add_argument('--out',default='centered.kmx')
    p.add_argument('--receipt',default='centered-receipt.json')
    args=p.parse_args()
    assert 95<=args.margin<=99 and 0<=args.anchor<=5
    F=samples()
    c,r,stats,changes=build(F,args.penalty,args.margin,args.anchor)
    c.save(args.out)
    stats['sha256']=hashlib.sha256(open(args.out,'rb').read()).hexdigest()
    with open(args.receipt,'w') as f:json.dump(dict(summary=stats,blocks=changes),f,indent=2)
    print(json.dumps(stats),flush=True)
