"""INV-034: common rank-one extraction outside the output matrix span.

The decrement criterion is exact. The order and candidate shortlist
are heuristic; reconstruction of every output slice is checked.
"""
from minimum_rank_basis import *

def xor_table(forms):
    result=[0]
    for v in forms:result += [u^v for u in result]
    return result

def mixed_matrices(a,w):
    n=len(a);h=len(a[0])
    return [tuple(sum(((a[i][j]>>b)&1)<<(j-1) for j in range(1,h))
                  for i in range(1,n)) for b in range(w)]

def extract(matrices):
    original=list(matrices);remaining=list(matrices)
    old=sum(map(mat_rank,remaining));total=old;products={};hist=Counter()
    while total:
        fs=[outer_factors(m) for m in remaining]
        counts={}
        for pairs in fs:
            r=len(pairs)
            if not r:continue
            u=xor_table([g for g,f in pairs]);v=xor_table([f for g,f in pairs])
            masks=[a for a in range(1,1<<r) if r<=7 or a.bit_count()<=2]
            for a in masks:
                for b in masks:
                    if (a&b).bit_count()%2:
                        key=(u[a],v[b])
                        counts[key]=counts.get(key,0)+1
        assert counts
        # Maximize the number of certified local decrements. Dict order
        # fixes tie breaking. Also test all slices, including those for
        # which the restricted candidate enumeration missed this pair.
        u,v=max(counts,key=counts.get)
        word=0;drop=0
        for i,m in enumerate(remaining):
            n=tuple(x^(v if u>>j&1 else 0) for j,x in enumerate(m))
            if mat_rank(n)==len(fs[i])-1:
                remaining[i]=n;word|=1<<i;drop+=1
        assert drop>=counts[u,v]>0
        total-=drop;hist[drop]+=1
        products[u,v]=products.get((u,v),0)^word
    assert not any(any(m) for m in remaining)
    groups={}
    for (u,v),word in products.items():
        if word:groups.setdefault(v,[]).append((u,word))
    for j,m in enumerate(original):
        reconstructed=[0]*len(m)
        for v,pairs in groups.items():
            for u,word in pairs:
                if word>>j&1:
                    for i in range(len(m)):
                        if u>>i&1:reconstructed[i]^=v
        assert tuple(reconstructed)==m
    return groups,dict(initial_rank_sum=old,extraction_steps=sum(hist.values()),
                       decrement_histogram=dict(hist),
                       rank_one_pairs=sum(map(len,groups.values())),
                       distinct_high_forms=len(groups))

def shared_plan(plan,original_basis):
    met,low,high,a,fs,changes=plan
    w=len(fs)
    if original_basis:
        def invert(v):
            for src,dst in reversed(changes):v^=((v>>src)&1)<<dst
            return v
        a=[[invert(v) for v in row] for row in a]
        changes=[]
    mats=mixed_matrices(a,w);groups,stats=extract(mats)
    meta=dict(met,**stats,original_basis=original_basis)
    # The fully resident architecture needs one clean temporary for
    # multi-output products. Batched architecture uses its existing one.
    meta['scratch']=(1<<len(low))+(1<<len(high))-2-len(low)-len(high)+1
    meta['estimate']=meta['scratch']+stats['rank_one_pairs']
    return (meta,low,high,a,[outer_factors(m) for m in mats],changes),groups

def resident_load(c,outputs,r,plan,groups,work):
    met,low,high,a,fs,changes=plan
    assert len(work)>=met['scratch'];it=iter(work)
    start=len(c.ops)
    U0=monomials(c,[r+i for i in low],it)
    V0=monomials(c,[r+i for i in high],it)
    tmp=next(it);prep=c.ops[start:]
    def fan(word,t):
        while word:
            b=word&-word;word^=b;j=b.bit_length()-1
            if t is None:c.add('X',outputs[j])
            else:c.add('CX',t,outputs[j])
    def form(basis,mask):
        qs=[basis[i+1] for i in range(mask.bit_length()) if mask>>i&1]
        p=qs[0]
        for q in qs[1:]:c.add('CX',q,p)
        return p,qs[1:]
    fan(a[0][0],None)
    for i in range(1,1<<len(low)):fan(a[i][0],U0[i])
    for j in range(1,1<<len(high)):fan(a[0][j],V0[j])
    for v,pairs in groups.items():
        q,vs=form(V0,v)
        for u,word in pairs:
            p,us=form(U0,u)
            if word.bit_count()==1:c.add('CCX',p,q,outputs[word.bit_length()-1])
            else:
                c.add('CCX',p,q,tmp);fan(word,tmp)
                c.ops.append(('HMR',tmp,0));c.ops.append(('CZIF',p,q,0))
            for z in reversed(us):c.add('CX',z,p)
        for z in reversed(vs):c.add('CX',z,q)
    for src,dst in reversed(changes):c.add('CX',outputs[src],outputs[dst])
    c.ops.extend(reversed(prep))

def run_shared(margin):
    ds=(2,3,4);h1,h2=13,14;data=domain()
    table={r:fit(r,dat,ds,h1,h2) for r,dat in data.items()}
    assert all(v is not None for v in table.values());del data
    words=words_for(table,ds,h1,h2)
    result=[];saved=jc.qrom_center
    with table_context(table,ds):
        tab=[CT.get(i,[0,0,0])[2] for i in range(256)]
        options=[exact_plan(tab,low)[0] for k in (3,4) for low in combinations(range(8),k)]
        short=[]
        for k in (3,4):
            sub=sorted((p for p in options if len(p[1])==k),
                       key=lambda p:p[0]['rank_after'])
            short.extend(sub[:3])
        special=next(p for p in options if p[1]==(0,1,6,7))
        if special not in short:short.append(special)
        choices=[]
        for plan in short:
            for original_basis in (False,True):
                p,g=shared_plan(plan,original_basis)
                choices.append((p,g))
                print(json.dumps(dict(shared=p[0])),flush=True)
        for k in (3,4):
            sub=[x for x in choices if len(x[0][1])==k]
            for batch in (0,4,8,12,16,24):
                if batch:
                    plan,groups=min(sub,key=lambda x:batch_estimate(x[0],x[1],batch))
                else:plan,groups=min(sub,key=lambda x:x[0][0]['estimate'])
                def loader(c,l,A):
                    if l!=2:saved(c,l,A);return
                    n=CW[l]-10
                    need=batch_workspace(len(plan[1]),len(plan[2]),batch) if batch else plan[0]['scratch']
                    work=list(range(A[n],A[n]+max(10,need)))
                    if batch:batch_load(c,A[:n],R,plan,groups,batch,work)
                    else:resident_load(c,A[:n],R,plan,groups,work)
                jc.qrom_center=loader
                try:
                    est,part,q=jc.select_lattice(words,ds,margin)
                    raw=jc.build_lattice(words,ds,part);ops,_,_=replay_cert(raw,True)
                    row=cost_proxy(raw,ops,margin)
                    info=dict(plan=plan[0],batch=batch,
                              batch_bound=batch_estimate(plan,groups,batch) if batch else None)
                    result.append((row['score_proxy'],raw,info,row))
                    print(json.dumps(dict(architecture=info,proxy=row)),flush=True)
                finally:jc.qrom_center=saved
    return table,result

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='shared-rank-one.kmx')
    p.add_argument('--receipt',default='shared-rank-one-receipt.json')
    args=p.parse_args()
    margin=float((1-RATIO)/F(D*2048))*0.999
    table,rows=run_shared(margin);rows.sort(key=lambda t:t[0])
    candidates=[]
    for batched in (False,True):
        _,raw,info,_=min((x for x in rows if bool(x[2]['batch'])==batched),key=lambda x:x[0])
        for c,mode,row in compile_variants(raw,margin):
            candidates.append((row['score_proxy'],c,info,mode,row))
    _,c,info,rowmode,row=min(candidates,key=lambda x:x[0])
    certify_table(c,table,13,14)
    save_ops(c.ops,args.out)
    receipt=dict(mode=rowmode,selected=row,architecture=info,
        alternatives=[dict(architecture=i,mode=m,**r) for _,_,i,m,r in candidates],
        exact_rank_one_reconstruction=True,valid_inputs=N,all_basis_inputs=1<<W,
        all_branches_certified=True,exact_phase_equality_to_integer_formula=True,
        inherited_relative_tolerance_ratio=str(RATIO),
        sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(receipt,f,indent=2)
    print(json.dumps(receipt),flush=True)
