"""INV-020: exact support quotient and bounded weighted compressor synthesis."""
from phase_compression import *
from functools import lru_cache

def normalize_values():
    x=np.arange(1<<W,dtype=np.uint32);v=x.copy();s=np.zeros(len(x),dtype=np.uint32)
    for amount in SHIFTS:
        flag=(v>>(W-amount))==0
        v=np.where(flag,v<<amount,v)
        s+=flag.astype(np.uint32)*(amount//2)
    return v,s

def support():
    v,s=normalize_values()
    rows=v>>R;z=(v&((1<<R)-1)).astype(np.int64)
    y=filtered_values(z)
    tab=np.zeros((256,3),dtype=np.uint64)
    for row,vals in TABLE.items():tab[row]=vals
    words=[]
    for l,P in [(1,z),(2,y)]:
        A=tab[rows,l]<<s.astype(np.uint64)
        # On x=0 the table is zero, so even the out-of-range shift is harmless.
        ab=[pack((A>>i)&1) for i in range(WIDTHS[l])]
        pb=[pack((P>>j)&1) for j in range(R if l==1 else M)]
        exponent=B+10+(R if l==1 else M);terms=[];direct=[];zero=0;fold=0
        for i,a in enumerate(ab):
            for j,b in enumerate(pb):
                w=i+j
                if w>=exponent:continue
                p=a&b
                if not p:zero+=1;continue
                if p==a:direct.append((w,0,i));fold+=1;continue
                if p==b:direct.append((w,1,j));fold+=1;continue
                terms.append((w,i,j))
        words.append(dict(l=l,terms=sorted(terms),direct=direct,zero=zero,fold=fold,exponent=exponent))
    return words

def classes(weights,exponent):
    Rg=sum(w<exponent-3 for w in weights)
    T=sum(w==exponent-3 for w in weights)
    return Rg,T

def segment_options(terms,exponent,max_scratch):
    # All contiguous segments of the sorted weighted product list.
    # A full-adder decreases the live bit count by one, but its garbage is
    # kept until uncomputation, so each compressor uses one extra wire.
    n=len(terms);options=[[] for _ in terms]
    for i in range(n):
        bins=Counter()
        for j in range(i,min(n,i+max_scratch)):
            bins[terms[j][0]]+=1
            cols=bins.copy();f=0
            for w in range(min(cols),exponent):
                if cols[w]>=3:
                    k=(cols[w]-1)//2
                    cols[w]-=2*k;cols[w+1]+=k;f+=k
            # Carries at exponent are integer turns and need not be phased.
            weights=[w for w,k in cols.items() if w<exponent for _ in range(k)]
            r,t=classes(weights,exponent)
            scratch=j-i+1+f
            if scratch<=max_scratch:
                options[i].append((j+1,scratch,j-i+1+f,r,t))
    return options

def partition(opts,capacity,gamma):
    n=len(opts);cost=[float('inf')]*(n+1);cost[n]=0;choice=[None]*n
    for i in range(n-1,-1,-1):
        for j,space,ccx,r,t in opts[i]:
            if space>capacity:continue
            val=ccx+gamma*r+t/4+cost[j]
            if val<cost[i]-1e-10:cost[i]=val;choice[i]=(j,ccx,r,t)
    if n and choice[0] is None:return None
    i=0;ends=[];counts=[0,0,0]
    while i<n:
        j,*v=choice[i];ends.append(j)
        counts=[a+b for a,b in zip(counts,v)];i=j
    return ends,counts

def weighted_batch(c,A,Z,terms,first,exponent,sign):
    start=len(c.ops);bins={};nextq=first
    for w,i,j in terms:
        q=nextq;nextq+=1
        c.add('CCX',A[i],Z[j],q);bins.setdefault(w,[]).append(q)
    for w in range(min(bins),exponent):
        col=bins.setdefault(w,[])
        while len(col)>=3:
            a,b,d=col[:3];del col[:3]
            t=nextq;nextq+=1
            compress(c,a,b,d,t);col.append(a)
            bins.setdefault(w+1,[]).append(t)
    prep=c.ops[start:]
    for w,col in sorted(bins.items()):
        for q in col:
            phase_angle(c,q,sign*(1<<w),1<<exponent)
    c.ops.extend(reversed(prep))

def build_weighted(words,plans=None):
    c=Circuit();norm=Normalizer(0).build()
    for op in norm.ops:c.add(*op)
    Z=list(range(R));Y=list(range(BASE,BASE+M))
    temp=list(range(BASE+M,BASE+2*M));carry=BASE+2*M
    for l in range(3):
        if l==2:
            start=len(c.ops);square_filtered(c,Z,Y,temp,carry);sq=c.ops[start:]
        first=BASE if l<2 else BASE+M
        A=list(range(first,first+WIDTHS[l]))
        complementary_qrom(c,l,A)
        start=len(c.ops);shift(c,A);shift_ops=c.ops[start:]
        if l==0:product_phase(c,A,Z,l,A[-1]+1)
        else:
            word=words[l-1];P=Z if l==1 else Y
            if plans is not None:
                sign=-1 if l==1 else 1;exp=word['exponent']
                for w,kind,i in word['direct']:
                    phase_angle(c,(A if kind==0 else P)[i],sign*(1<<w),1<<exp)
                start=0
                for end in plans[l-1]:
                    weighted_batch(c,A,P,word['terms'][start:end],A[-1]+1,exp,sign)
                    start=end
                assert start==len(word['terms'])
        c.ops.extend(reversed(shift_ops));erase_anf(c,l,A)
        if l==2:c.ops.extend(reversed(sq))
    c.ops.extend(reversed(norm.ops))
    return c

def search(words,margin):
    # The empty-product skeleton establishes the fixed resource cost.
    core=build_weighted(words);ops,_,_=replay_cert(core,True);core.ops=ops
    fixed=cost_proxy(core,ops,margin)
    first=[BASE+WIDTHS[1],BASE+M+WIDTHS[2]]
    options=[segment_options(w['terms'],w['exponent'],96-f) for w,f in zip(words,first)]
    best=None;hist=[]
    for Q in range(max(fixed['Q'],max(first)+1),97):
        for gamma in (6.5,7.5,8.5,9.5):
            out=[partition(o,Q-f,gamma) for o,f in zip(options,first)]
            if any(v is None for v in out):continue
            ccx=fixed['CCX'];r=fixed['R'];t=fixed['T']
            for w,(_,v) in zip(words,out):
                ccx+=v[0];r+=v[1];t+=v[2]
                dr,dt=classes([a[0] for a in w['direct']],w['exponent'])
                r+=dr;t+=dt
            price=(.56*log2(r/(pi*margin))+5.3)/4
            score=Q*(ccx+t/4+r*price)
            row=dict(Q_cap=Q,gamma=gamma,estimated_CCX=ccx,estimated_R=r,estimated_T=t,estimated_score=score)
            hist.append(row)
            if best is None or score<best[0]:best=(score,[v[0] for v in out],row)
    assert best is not None
    return best,hist

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='weighted.kmx')
    p.add_argument('--receipt',default='weighted-receipt.json')
    args=p.parse_args()
    cert,_=bound(H,1252);margin=float((1-cert)/F(D*2048))
    # Reconstruct INV-019 selection exactly as before.
    baseline=build_filtered();ops,_,_=replay_cert(baseline,True);baseline.ops=ops
    old=cost_proxy(baseline,ops,margin);old_limit=1
    for limit in (3,7,15):
        c=build_grouped(limit);ops,_,_=replay_cert(c,True);c.ops=ops
        row=cost_proxy(c,ops,margin)
        if row['score_proxy']<old['score_proxy']:baseline,old,old_limit=c,row,limit
    words=support();(_,plans,estimate),hist=search(words,margin)
    c=build_weighted(words,plans);ops,_,_=replay_cert(c,True);c.ops=ops
    row=cost_proxy(c,ops,margin)
    # Stronger than checking the approximate target: every input, every
    # measurement branch, exactly equal phase on the uint64 grid.
    planes=[0]*64
    exact_phase(baseline,planes,1);exact_phase(c,planes,-1)
    assert not any(planes)
    assert row['score_proxy']<old['score_proxy'],(row,old)
    save_ops(ops,args.out)
    stats=dict(baseline_INV019=old,baseline_limit=old_limit,selected=row,
        estimated=estimate,search_rows=len(hist),
        support=[dict(l=w['l'],zero=w['zero'],fold=w['fold'],remaining=len(w['terms'])) for w in words],
        all_basis_inputs=1<<W,all_branches_certified=True,exact_phase_equality=True,
        inherited_certified_ratio=float(cert),sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(stats,f,indent=2)
    print(json.dumps(stats),flush=True)
