"""INV-012: exact parity-anchor elimination and absolute-slack-aware scoring.
The initial partition selector is adapted from INV-011; original files unchanged.
"""
from lowqubit_walsh import *
from fractions import Fraction
from math import pi,log2

def initial_partition(F,max_m=18):
    initial=plan(F,4,95)
    base={(a,m):(a,m,centered_terms(F,a,m,(cs,t,b),98,3)[0],0,0)
          for a,m,cs,t,b in initial}
    choices={}; children={}; roots=[]
    def candidate(a,m):
        if (a,m) in base:return base[a,m]
        if m>max_m:return None
        cs,t,b=terms(F,a,m,95)
        new,_=centered_terms(F,a,m,(cs,t,b),98,3)
        return a,m,new,0,0
    # Construct only the original partition tree plus one split of each leaf.
    def tree(a,m,extra=False):
        if a>N:return None
        key=(a,m)
        c=candidate(a,m)
        if c is not None:choices[key]=c
        if m and not extra:
            if key not in base or m<=max_m+1:
                sub=[tree(a,m-1,key in base),tree(a+(1<<(m-1)),m-1,key in base)]
                kids=[k for k in sub if k is not None]
                if all(k in choices or k in children for k in kids):children[key]=kids
        return key
    roots=[tree(1<<j,j) for j in range(W)]
    def dp(key,penalty,weights):
        opt=[]
        if key in choices:
            block=choices[key]
            c=penalty+len(block[2])+sum(weights.get(k,1.0) for k,v in block[2].items() if k and v%U)
            opt.append((c,[block]))
        if key in children:
            sub=[dp(k,penalty,weights) for k in children[key]]
            opt.append((sum(c for c,_ in sub),[b for _,bs in sub for b in bs]))
        return min(opt,key=lambda x:x[0])
    def resource(blocks):
        root=Node();glob=defaultdict(int);local=0
        for b in blocks:
            root.insert(b)
            for k,v in b[2].items():
                local+=int(v%U!=0)
                if k:glob[k]-=v
        R=local+sum(v%U!=0 for v in glob.values())
        opts=[]
        for Q in range(W+2,31):
            ccx,forest=forest_for(root,Q)
            opts.append((Q*(ccx+8.28*R),Q,ccx,R,forest))
        return min(opts,key=lambda x:x[0])
    old=list(base.values());best=old;best_r=resource(best)
    history=[dict(kind='INV-010',blocks=len(best),proxy=best_r[0],Q=best_r[1],CCX=best_r[2],R=best_r[3])]
    for penalty in (0,4,16,64,256):
        weights={}
        for iteration in range(3):
            bs=[b for root in roots for b in dp(root,penalty,weights)[1]]
            r=resource(bs)
            history.append(dict(penalty=penalty,iteration=iteration,blocks=len(bs),proxy=r[0],Q=r[1],CCX=r[2],R=r[3]))
            if r[0]<best_r[0]:best,best_r=bs,r
            # Reweight shared masks to approximate the fixed global rotation
            # charge. This is a heuristic; actual candidate scoring is exact
            # for Q, CCX and R and never relies on the additive surrogate.
            freq=defaultdict(int)
            for a,m,cs,*_ in bs:
                for k,v in cs.items():
                    if k and v%U:freq[k]+=1
            weights={k:1/n for k,n in freq.items()}
    return best

def unpack(F,b):
    a,m,cs,*_=b;L=1<<m;n=min(L,N-a+1)
    step=1<<max(0,m-16);den=1<<max(0,16-m)
    assert all(v%den==0 for v in cs.values())
    w={k:(int(v)//den)*step for k,v in cs.items()}
    arr=np.zeros(L,dtype=np.int64)
    for k,v in w.items():arr[k]=v
    target=F[a:a+n]*L
    # In integer units S*L, f differs from F/S by at most 1/S.
    # This conservative tolerance covers that discrepancy.
    tol=L*(F[a:a+n]//D-1)
    residual=target-fwht(arr)[:n]
    return a,m,L,n,step,den,w,residual,tol

def slack(F,blocks):
    vals=[]
    for b in blocks:
        a,m,L,n,step,den,w,r,t=unpack(F,b)
        vals.append(Fraction(int(np.min(t-np.abs(r))),S*L))
    return min(vals)

def sign(x,k):
    return 1-2*(np.bitwise_count(x & np.uint32(k)).astype(np.int64)&1)

def midpoint(lo,hi,g):
    # Return a lattice point closest to the real midpoint, if feasible.
    l=-((-lo)//g);h=hi//g
    return None if l>h else g*((l+h)//2)

def correct(r,t,x,j,step,reserve):
    # The correction is d0+dj*chi_j. Each parity class has an
    # independent interval. Require class shifts divisible by 2*step
    # so both reconstructed Walsh coefficients lie on the exact grid.
    if j==0:
        u=midpoint(int(np.max(r-t))+reserve,int(np.min(r+t))-reserve,step)
        if u is None:return None
        return u,0,r-u
    s=sign(x,j);offset=[]
    for p in (1,-1):
        ids=s==p
        if not np.any(ids):
            offset.append(0);continue
        lo=int(np.max(r[ids]-t[ids]))+reserve
        hi=int(np.min(r[ids]+t[ids]))-reserve
        u=midpoint(lo,hi,2*step)
        if u is None:return None
        offset.append(u)
    d0=(offset[0]+offset[1])//2;dj=(offset[0]-offset[1])//2
    return d0,dj,r-d0-dj*s

def refine(F,b,target_slack,limit=32,prune=True):
    a,m,L,n,step,den,w,r,t=unpack(F,b)
    if n==0:return b
    x=np.arange(n,dtype=np.uint32)
    num=target_slack.numerator*S*L
    reserve=max(1,(num+target_slack.denominator-1)//target_slack.denominator)
    # First maximize the absolute slack over constant translations.
    ans=correct(r,t,x,0,step,reserve)
    if ans is not None:
        d0,_,nr=ans
        w[0]=w.get(0,0)+d0;r=nr
    if int(np.min(t-np.abs(r)))<reserve:return b
    if prune:
        keys=sorted((k for k in w if k and w[k]),key=lambda k:(abs(w[k]),k))[:limit]
        for k in keys:
            if not w.get(k):continue
            rr=r+w[k]*sign(x,k)
            anchors=[0]
            # Retune already-present parity terms, avoiding new support.
            for j in (k^(1<<(k.bit_length()-1)),1<<(k.bit_length()-1)):
                if j and j!=k and w.get(j) and j not in anchors:anchors.append(j)
            candidates=[]
            for j in anchors:
                ans=correct(rr,t,x,j,step,reserve)
                if ans is None:continue
                d0,dj,nr=ans
                z=dict(w);z[k]=0;z[0]=z.get(0,0)+d0
                if j:z[j]=z.get(j,0)+dj
                if sum(v!=0 for v in z.values())>=sum(v!=0 for v in w.values()):continue
                s=int(np.min(t-np.abs(nr)))
                assert s>=reserve
                candidates.append((s,z,nr))
            if candidates:
                _,w,r=max(candidates,key=lambda v:v[0])
    # Independent exact replay: no reliance on incremental residual bookkeeping.
    arr=np.zeros(L,dtype=np.int64)
    for k,v in w.items():
        assert v%step==0
        arr[k]=v
    target=F[a:a+n]*L
    assert np.array_equal(r,target-fwht(arr)[:n])
    assert int(np.min(t-np.abs(r)))>=reserve
    cs={k:(v//step)*den for k,v in w.items() if v}
    return a,m,cs,0,0

def resources(F,blocks):
    root=Node();glob=defaultdict(int);local=[]
    for b in blocks:
        root.insert(b)
        for k,v in b[2].items():
            if v%U:local.append(v%U)
            if k:glob[k]-=v
    angles=local+[v%U for v in glob.values() if v%U]
    R=sum(v%(U//8)!=0 for v in angles)
    T=sum(v%(U//4)!=0 and v%(U//8)==0 for v in angles)
    lower=slack(F,blocks)
    assert lower>0
    eps=pi*float(lower)/R if R else None
    rotation_price=(.56*log2(1/eps)+5.3) if R else 0
    costs=[]
    for Q in range(W+2,31):
        ccx,forest=forest_for(root,Q)
        cost=Q*(ccx+(T+R*rotation_price)/4)
        costs.append((cost,Q,ccx,forest))
    cost,Q,ccx,forest=min(costs,key=lambda x:x[0])
    return dict(score_proxy=cost,Q=Q,CCX=ccx,rotations_actual=len(angles),general_rotations=R,t_like=T,certified_absolute_slack=float(lower),rotation_eps_proxy=eps,rotation_T_price=rotation_price),forest

def build(F):
    old=initial_partition(F)
    base,forest=resources(F,old)
    best=old;best_row=base;best_forest=forest;hist=[dict(kind='INV-011',**base)]
    lower=slack(F,old)
    for factor,prune in [(Fraction(1),False),(Fraction(1,2),True),(Fraction(1),True),(Fraction(2),True),(Fraction(4),True)]:
        bs=[refine(F,b,lower*factor,prune=prune) for b in old]
        row,f=resources(F,bs)
        row=dict(factor=str(factor),prune=prune,**row)
        hist.append(row)
        if row['score_proxy']<best_row['score_proxy']:
            best,best_row,best_forest=bs,row,f
    stats=check(F,best);assert stats['bad']==0
    c,r=compile_low(best,best_row['Q'],best_forest,best_row['CCX'])
    assert len(r)==best_row['rotations_actual'] and symbolic_check(c,r)
    return c,dict(**c.summary(),**stats,selected=best_row,history=hist)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='slack.kmx')
    p.add_argument('--receipt',default='slack-receipt.json')
    args=p.parse_args()
    c,stats=build(samples())
    c.save(args.out)
    stats['sha256']=hashlib.sha256(open(args.out,'rb').read()).hexdigest()
    with open(args.receipt,'w') as f:json.dump(stats,f,indent=2)
    print(json.dumps(stats),flush=True)
