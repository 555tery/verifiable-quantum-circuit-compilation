"""INV-031: global ANF slice factorization with streamed monomial controls."""
from ranked_qrom import *
from itertools import combinations

def slice_factor(table,low):
    m=(len(table)-1).bit_length();high=tuple(i for i in range(m) if i not in low)
    def lift(x,indices):return sum(((x>>j)&1)<<i for j,i in enumerate(indices))
    nl=1<<len(low);nh=1<<len(high)
    a=[[int(table[lift(x,low)|lift(y,high)]) for y in range(nh)] for x in range(nl)]
    # Transform only the streamed variables, leaving high truth tables.
    for i in range(len(low)):
        for x in range(nl):
            if x>>i&1:a[x]=[u^v for u,v in zip(a[x],a[x^(1<<i)])]
    slices=[rank_anf(row,len(high)) for row in a]
    # Reconstruct each high truth table from rank_anf (verified there);
    # invert the streamed Mobius transform as an independent test.
    for x in range(nl):
        for y in range(nh):
            s=x;v=0
            while True:
                v^=a[s][y]
                if not s:break
                s=(s-1)&x
            assert v==int(table[lift(x,low)|lift(y,high)])
    return high,slices

def metrics(low,high,slices):
    # At most one extra product bit; monomials in high basis are
    # resident, monomials in low variables are visited by depth.
    k=len(low);h=len(high)
    rank=sum(len(p) for _,p in slices[1:])
    nonzero=[i for i,(v,p) in enumerate(slices) if v or p]
    live={0}
    for i in nonzero:
        # canonical increasing-index prefix path
        while i:
            live.add(i);i^=1<<(i.bit_length()-1)
    streamed=sum(i.bit_count()>=2 for i in live)
    resident=(1<<h)-1-h
    return dict(low=list(low),high=list(high),slice_rank=rank,
                base_rank=len(slices[0][1]),streamed_products=streamed,
                resident_products=resident,scratch=resident+max(0,k-1)+1,
                estimate=rank+streamed+resident)

def plans_for(table,max_high=5):
    m=(len(table)-1).bit_length();rows=[]
    for h in range(2,min(max_high,m-2)+1):
        for high in combinations(range(m),h):
            low=tuple(i for i in range(m) if i not in high)
            high2,slices=slice_factor(table,low)
            assert high==high2
            met=metrics(low,high,slices)
            rows.append((met,low,high,slices))
    # Keep one lowest count decomposition at each workspace requirement.
    best={}
    for met,low,high,slices in rows:
        key=met['scratch']
        if key not in best or met['estimate']<best[key][0]['estimate']:
            best[key]=(met,low,high,slices)
    return list(best.values())

def global_load(c,outputs,r,plan,work):
    met,low,high,slices=plan
    assert len(work)>=met['scratch']
    it=iter(work)
    start=len(c.ops);basis=monomials(c,[r+i for i in high],it);prep=c.ops[start:]
    flags=[next(it) for _ in range(max(0,len(low)-1))]
    tmp=next(it)
    live={0}
    for i,(v,p) in enumerate(slices):
        if not v and not p:continue
        while i:
            live.add(i);i^=1<<(i.bit_length()-1)
    def fanout(word,t):
        while word:
            b=word&-word;word^=b;j=b.bit_length()-1
            if t is None:c.add('X',outputs[j])
            else:c.add('CX',t,outputs[j])
    def emit(m,H):
        const,pairs=slices[m]
        fanout(const,H)
        for word,form in pairs:
            qs=[basis[i] for i in range(1,1<<len(high)) if form>>i&1]
            p=qs[0]
            for q in qs[1:]:c.add('CX',q,p)
            if H is None:fanout(word,p)
            elif word.bit_count()==1:c.add('CCX',H,p,outputs[word.bit_length()-1])
            else:
                c.add('CCX',H,p,tmp);fanout(word,tmp)
                c.ops.append(('HMR',tmp,0));c.ops.append(('CZIF',H,p,0))
            for q in reversed(qs[1:]):c.add('CX',q,p)
    def visit(m,H,j,depth):
        emit(m,H)
        for i in range(j,len(low)):
            n=m|(1<<i)
            if n not in live:continue
            q=r+low[i]
            if H is None:visit(n,q,i+1,depth)
            else:
                t=flags[depth]
                c.add('CCX',H,q,t);visit(n,t,i+1,depth+1)
                c.ops.append(('HMR',t,0));c.ops.append(('CZIF',H,q,0))
    visit(0,None,0,0)
    c.ops.extend(reversed(prep))

def loader_factory(plans):
    original=jc.qrom_center
    def load(c,l,A):
        plan=plans[l]
        if plan is None:original(c,l,A);return
        n=CW[l]-10;need=plan[0]['scratch']
        work=list(range(A[n],A[n]+max(10,need)))
        global_load(c,A[:n],R,plan,work)
    return load

def run_global(margin):
    ds=(2,3,4);h1,h2=13,14;data=domain()
    table={r:fit(r,dat,ds,h1,h2) for r,dat in data.items()}
    assert all(v is not None for v in table.values())
    del data
    words=words_for(table,ds,h1,h2)
    result=[]
    saved=jc.qrom_center
    with table_context(table,ds):
        choices=[]
        for l in range(3):
            tab=[CT.get(i,[0,0,0])[l] for i in range(256)]
            options=plans_for(tab)
            choices.append(options)
            print(json.dumps(dict(coefficient=l,pareto=[p[0] for p in options])),flush=True)
        for cap in (10,16,24,32,40):
            for subset in ((2,),(1,2),(0,1,2)):
                plans=[None]*3
                for l in subset:
                    p=[x for x in choices[l] if x[0]['scratch']<=cap]
                    if p:plans[l]=min(p,key=lambda x:x[0]['estimate'])
                if not any(plans):continue
                # Factory must capture the original loader, not a prior wrapper.
                # Reset between architectures.
                jc.qrom_center=saved
                jc.qrom_center=loader_factory(plans)
                try:
                    est,part,q=jc.select_lattice(words,ds,margin)
                    raw=jc.build_lattice(words,ds,part)
                    ops,_,_=replay_cert(raw,True);row=cost_proxy(raw,ops,margin)
                    info=dict(cap=cap,subset=subset,plans=[None if p is None else p[0] for p in plans])
                    result.append((row['score_proxy'],raw,info,row))
                    print(json.dumps(dict(architecture=info,proxy=row)),flush=True)
                finally:jc.qrom_center=saved
    return table,result

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='global-slices.kmx')
    p.add_argument('--receipt',default='global-slices-receipt.json')
    args=p.parse_args()
    margin=float((1-RATIO)/F(D*2048))*0.999
    table,rows=run_global(margin)
    rows.sort(key=lambda t:t[0])
    candidates=[]
    for _,raw,info,_ in rows[:2]:
        for c,mode,row in compile_variants(raw,margin):
            candidates.append((row['score_proxy'],c,info,mode,row))
    _,c,info,mode,row=min(candidates,key=lambda x:x[0])
    certify_table(c,table,13,14)
    save_ops(c.ops,args.out)
    receipt=dict(mode=mode,selected=row,architecture=info,
        alternatives=[dict(architecture=i,mode=m,**r) for _,_,i,m,r in candidates],
        exact_global_slice_factorizations=True,valid_inputs=N,all_basis_inputs=1<<W,
        all_branches_certified=True,exact_phase_equality_to_integer_formula=True,
        inherited_relative_tolerance_ratio=str(RATIO),
        sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(receipt,f,indent=2)
    print(json.dumps(receipt),flush=True)
