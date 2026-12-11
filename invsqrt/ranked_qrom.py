"""INV-030: block ANF rank factorization of vector-valued QROM.
Rank is exact over F2; no approximation changes relative to each parent.
"""
from adaptive_linear import *
import joint_coefficients as jc
import adaptive_linear as al

def rank_anf(values,k):
    """Return constant word and pairs (output vector, low ANF mask)."""
    a=list(map(int,values));assert len(a)==1<<k
    for i in range(k):
        for m in range(1<<k):
            if m>>i&1:a[m]^=a[m^(1<<i)]
    basis={};vectors=[];forms=[]
    for m,w in enumerate(a[1:],1):
        v=w;comb=0
        while v:
            p=v.bit_length()-1
            if p not in basis:
                j=len(vectors);basis[p]=(v,j);vectors.append(v);forms.append(0)
                comb^=1<<j;break
            b,j=basis[p];v^=b;comb^=1<<j
        for j in range(len(vectors)):
            if comb>>j&1:forms[j]|=1<<m
    pairs=list(zip(vectors,forms))
    # Independently check the factorization at every low address.
    for x,w in enumerate(values):
        y=a[0]
        for b,f in pairs:
            s=x;p=0
            while s:
                p^=(f>>s)&1;s=(s-1)&x
            if p:y^=b
        assert y==int(w)
    return a[0],pairs

def rank_blocks(table,k):
    blocks={}
    for h in range(len(table)>>k):
        vals=table[h<<k:(h+1)<<k]
        if not any(vals):continue
        blocks[h]=rank_anf(vals,k)
    return blocks

def ranked_load(c,table,outputs,r,k,work):
    m=W-r;assert 1<=k<m
    blocks=rank_blocks(table,k)
    it=iter(work);start=len(c.ops)
    low=monomials(c,list(range(r,r+k)),it)
    prep=c.ops[start:]
    flags=[next(it) for _ in range(m-k)]
    tmp=next(it)
    leaves={(m-k,h):h for h in blocks}
    def fanout(word,t):
        while word:
            b=word&-word;word^=b;j=b.bit_length()-1
            c.add('CX',t,outputs[j])
    def leaf(h,H):
        const,pairs=blocks[h]
        fanout(const,H)
        for word,form in pairs:
            qs=[low[m] for m in range(1,1<<k) if form>>m&1]
            assert qs
            p=qs[0]
            for q in qs[1:]:c.add('CX',q,p)
            c.add('CCX',H,p,tmp);fanout(word,tmp)
            c.ops.append(('HMR',tmp,0));c.ops.append(('CZIF',H,p,0))
            for q in reversed(qs[1:]):c.add('CX',q,p)
    tree_walk(c,list(range(W-1,r+k-1,-1)),flags,leaves,leaf)
    c.ops.extend(reversed(prep))

def scratch_need(m,k):return (1<<k)-1-k+(m-k)+1

def stats_for(table,k):
    b=rank_blocks(table,k)
    return dict(blocks=len(b),rank_sum=sum(len(p) for _,p in b.values()),
                max_rank=max(len(p) for _,p in b.values()),
                max_possible_rank=len(b)*((1<<k)-1))

def qrom_factory(k):
    def loader(c,l,A):
        n=CW[l]-10;m=W-R
        table=[CT.get(i,[0,0,0])[l] for i in range(1<<m)]
        need=scratch_need(m,k)
        work=list(range(A[n],A[n]+max(10,need)))
        ranked_load(c,table,A[:n],R,k,work)
    return loader

def linear_factory(k):
    def loader(c,sp,A,B,flags):
        r=sp['rmin'];m=W-r
        table=[int(a)|(int(b)<<sp['n0']) for a,b in sp['table']]
        need=scratch_need(m,k);work=list(flags)
        work+=list(range(max(A+B+work)+1,max(A+B+work)+1+max(0,need-len(work))))
        ranked_load(c,table,A+B,r,k,work)
    return loader

def quadratic(margin):
    # Reconstruct the verified INV-028 architecture, not its sampled outputs.
    ds=(2,3,4);h1,h2=13,14;data=domain()
    table={r:fit(r,dat,ds,h1,h2) for r,dat in data.items()}
    assert all(v is not None for v in table.values())
    del data
    words=words_for(table,ds,h1,h2)
    result=[]
    saved=jc.qrom_center
    try:
        for k in (0,2,3,4):
            jc.qrom_center=saved if not k else qrom_factory(k)
            with table_context(table,ds):
                est,plan,cap=jc.select_lattice(words,ds,margin)
                raw=jc.build_lattice(words,ds,plan)
                stats=[stats_for([CT.get(i,[0,0,0])[l] for i in range(256)],k)
                       for l in range(3)] if k else []
            ops,_,_=replay_cert(raw,True);row=cost_proxy(raw,ops,margin)
            result.append((row['score_proxy'],raw,dict(family='quadratic',k=k,ranks=stats,
                            table=table,ds=ds,h1=h1,h2=h2),row))
            print(json.dumps(dict(family='quadratic',k=k,ranks=stats,proxy=row)),flush=True)
    finally:jc.qrom_center=saved
    return result

def linear(margin):
    lo,hi=normalized_intervals();result=[]
    saved=al.load_joint
    try:
        for ds in ((3,7),(4,7)):
            sp=spec(adaptive_table(lo,hi,*ds),ds);word=support_linear(sp)
            table=[int(a)|(int(b)<<sp['n0']) for a,b in sp['table']]
            for k in (0,2,3,4):
                al.load_joint=saved if not k else linear_factory(k)
                est,plan,cap=al.select_linear(sp,word,margin);raw=al.build_linear(sp,word,plan)
                ops,_,_=replay_cert(raw,True);row=cost_proxy(raw,ops,margin)
                stats=stats_for(table,k) if k else {}
                result.append((row['score_proxy'],raw,dict(family='linear',k=k,ranks=stats,sp=sp),row))
                print(json.dumps(dict(family='linear',ds=ds,k=k,ranks=stats,proxy=row)),flush=True)
    finally:al.load_joint=saved
    return result

def brief(info):
    return {k:v for k,v in info.items() if k not in ('table','sp')}

def compile_variants(raw,margin):
    c,res=optimize(raw,margin);yield c,'affine',res['selected']
    d,s=ContractionCompiler(raw).run()
    yield d,'contraction',cost_proxy(d,d.ops,margin)
    ops,_=collect(d);e=Circuit();e.used=d.used.copy();e.ops=ops
    yield e,'contraction_collected',cost_proxy(e,e.ops,margin)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='ranked-qrom.kmx')
    p.add_argument('--receipt',default='ranked-qrom-receipt.json')
    args=p.parse_args()
    margin=float((1-RATIO)/F(D*2048))*0.999
    rows=quadratic(margin)+linear(margin)
    # Compare one best ranked candidate from each family and the best
    # unmodified quadratic parent; do not silently select a prior circuit.
    candidates=[];baselines=[]
    for family in ('quadratic','linear'):
        sub=[r for r in rows if r[2]['family']==family]
        for ranked in (False,True):
            _,raw,info,_=min((r for r in sub if bool(r[2]['k'])==ranked),key=lambda r:r[0])
            for c,mode,row in compile_variants(raw,margin):
                (candidates if ranked else baselines).append((row['score_proxy'],c,info,mode,row))
    _,c,info,mode,row=min(candidates,key=lambda x:x[0])
    if info['family']=='quadratic':
        certify_table(c,info['table'],info['h1'],info['h2'])
    else:certify_linear(c,info['sp'])
    save_ops(c.ops,args.out)
    receipt=dict(mode=mode,selected=row,architecture=brief(info),
        baseline_alternatives=[dict(architecture=brief(i),mode=m,**r) for _,_,i,m,r in baselines],
        ranked_alternatives=[dict(architecture=brief(i),mode=m,**r) for _,_,i,m,r in candidates],
        exact_local_rank_factorizations=True,valid_inputs=N,all_basis_inputs=1<<W,
        all_branches_certified=True,exact_phase_equality_to_integer_formula=True,
        inherited_relative_tolerance_ratio=str(RATIO),
        sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(receipt,f,indent=2)
    print(json.dumps(receipt),flush=True)
