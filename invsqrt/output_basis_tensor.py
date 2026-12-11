"""INV-032: mixed tensor rank via output GL(w,2) basis changes.
Two resident monomial bases, arbitrary linear forms on each side.
"""
from global_slices import *

def mat_rank(rows):
    basis={}
    for v in rows:
        while v:
            p=v.bit_length()-1
            if p not in basis:basis[p]=v;break
            v^=basis[p]
    return len(basis)

def outer_factors(rows):
    # Row elimination with coordinate recovery: rows = sum_j g_j f_j^T.
    basis={};forms=[];left=[]
    for i,w in enumerate(rows):
        v=w;comb=0
        while v:
            p=v.bit_length()-1
            if p not in basis:
                j=len(forms);basis[p]=(v,j);forms.append(v);left.append(0)
                comb^=1<<j;break
            z,j=basis[p];v^=z;comb^=1<<j
        for j in range(len(forms)):
            if comb>>j&1:left[j]|=1<<i
    assert len(forms)==mat_rank(rows)
    for i,w in enumerate(rows):
        v=0
        for g,f in zip(left,forms):
            if g>>i&1:v^=f
        assert v==w
    return list(zip(left,forms))

def tensor_plan(table,low):
    m=(len(table)-1).bit_length()
    high=tuple(i for i in range(m) if i not in low)
    def lift(x,p):return sum(((x>>j)&1)<<i for j,i in enumerate(p))
    n=1<<len(low);h=1<<len(high);w=max(table).bit_length()
    a=[[int(table[lift(i,low)|lift(j,high)]) for j in range(h)] for i in range(n)]
    for bit in range(len(low)):
        for i in range(n):
            if i>>bit&1:a[i]=[x^y for x,y in zip(a[i],a[i^(1<<bit)])]
    for bit in range(len(high)):
        for j in range(h):
            if j>>bit&1:
                for i in range(n):a[i][j]^=a[i][j^(1<<bit)]
    mats=[tuple(sum(((a[i][j]>>b)&1)<<(j-1) for j in range(1,h))
                for i in range(1,n)) for b in range(w)]
    ranks=[mat_rank(x) for x in mats];before=sum(ranks);changes=[]
    # Greedy elementary row operations on the output space.
    # This proves a constructive upper bound, not globally minimal CP rank.
    while True:
        best=None
        for i in range(w):
            if not ranks[i]:continue
            for j in range(w):
                if i==j or not ranks[j]:continue
                mat=tuple(x^y for x,y in zip(mats[i],mats[j]))
                r=mat_rank(mat);gain=ranks[i]-r
                if gain>0 and (best is None or gain>best[0]):best=(gain,i,j,mat,r)
        if best is None:break
        _,i,j,mat,r=best;mats[i]=mat;ranks[i]=r;changes.append((j,i))
        for ii in range(n):
            for jj in range(h):a[ii][jj]^=((a[ii][jj]>>j)&1)<<i
    factors=[outer_factors(mat) for mat in mats]
    # Reconstruct the tensor after the exact output basis transform.
    for i in range(1,n):
        for j in range(1,h):
            v=0
            for b,fs in enumerate(factors):
                t=0
                for g,f in fs:t^=((g>>(i-1))&1)&((f>>(j-1))&1)
                v|=t<<b
            assert v==a[i][j]
    # Pure terms are left in the transformed ANF; independently invert the
    # basis changes and verify every original table entry.
    for i in range(n):
        for j in range(h):
            v=0;ii=i
            while True:
                jj=j
                while True:
                    v^=a[ii][jj]
                    if not jj:break
                    jj=(jj-1)&j
                if not ii:break
                ii=(ii-1)&i
            for src,dst in reversed(changes):v^=((v>>src)&1)<<dst
            assert v==table[lift(i,low)|lift(j,high)]
    scratch=n+h-2-m
    met=dict(low=list(low),high=list(high),rank_before=before,rank_after=sum(ranks),
             changes=len(changes),scratch=scratch,estimate=scratch+sum(ranks))
    return met,low,high,a,factors,changes

def all_tensor_plans(table):
    m=(len(table)-1).bit_length();best={}
    for k in (3,4):
        for low in combinations(range(m),k):
            plan=tensor_plan(table,low);met=plan[0]
            key=met['scratch']
            if key not in best or met['estimate']<best[key][0]['estimate']:best[key]=plan
    return list(best.values())

def tensor_load(c,outputs,r,plan,work):
    met,low,high,a,factors,changes=plan
    assert len(work)>=met['scratch'];it=iter(work)
    start=len(c.ops)
    U0=monomials(c,[r+i for i in low],it)
    V0=monomials(c,[r+i for i in high],it)
    prep=c.ops[start:]
    def fan(word,t):
        while word:
            b=word&-word;word^=b;j=b.bit_length()-1
            if t is None:c.add('X',outputs[j])
            else:c.add('CX',t,outputs[j])
    fan(a[0][0],None)
    for i in range(1,1<<len(low)):fan(a[i][0],U0[i])
    for j in range(1,1<<len(high)):fan(a[0][j],V0[j])
    def form(basis,mask):
        qs=[basis[i+1] for i in range(mask.bit_length()) if mask>>i&1]
        p=qs[0]
        for q in qs[1:]:c.add('CX',q,p)
        return p,qs[1:]
    for bit,fs in enumerate(factors):
        for g,f in fs:
            p,us=form(U0,g);q,vs=form(V0,f)
            c.add('CCX',p,q,outputs[bit])
            for t in reversed(vs):c.add('CX',t,q)
            for t in reversed(us):c.add('CX',t,p)
    for src,dst in reversed(changes):c.add('CX',outputs[src],outputs[dst])
    c.ops.extend(reversed(prep))

def tensor_factory(plans,original):
    def load(c,l,A):
        plan=plans[l]
        if plan is None:original(c,l,A);return
        n=CW[l]-10;need=plan[0]['scratch']
        work=list(range(A[n],A[n]+max(10,need)))
        tensor_load(c,A[:n],R,plan,work)
    return load

def run_tensor(margin):
    ds=(2,3,4);h1,h2=13,14;data=domain()
    table={r:fit(r,dat,ds,h1,h2) for r,dat in data.items()}
    assert all(v is not None for v in table.values())
    del data
    words=words_for(table,ds,h1,h2)
    result=[];saved=jc.qrom_center
    with table_context(table,ds):
        choices=[]
        for l in range(3):
            tab=[CT.get(i,[0,0,0])[l] for i in range(256)]
            options=all_tensor_plans(tab);choices.append(options)
            print(json.dumps(dict(coefficient=l,tensor_frontier=[p[0] for p in options])),flush=True)
        for cap in (22,30):
            for subset in ((2,),(1,),(1,2),(0,1,2)):
                plans=[None]*3
                for l in subset:
                    p=[x for x in choices[l] if x[0]['scratch']<=cap]
                    if p:plans[l]=min(p,key=lambda x:x[0]['estimate'])
                if not any(plans):continue
                jc.qrom_center=tensor_factory(plans,saved)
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
    p.add_argument('--out',default='output-basis-tensor.kmx')
    p.add_argument('--receipt',default='output-basis-tensor-receipt.json')
    args=p.parse_args()
    margin=float((1-RATIO)/F(D*2048))*0.999
    table,rows=run_tensor(margin)
    rows.sort(key=lambda t:t[0]);candidates=[]
    for _,raw,info,_ in rows[:2]:
        for c,mode,row in compile_variants(raw,margin):
            candidates.append((row['score_proxy'],c,info,mode,row))
    _,c,info,mode,row=min(candidates,key=lambda x:x[0])
    certify_table(c,table,13,14)
    save_ops(c.ops,args.out)
    receipt=dict(mode=mode,selected=row,architecture=info,
        alternatives=[dict(architecture=i,mode=m,**r) for _,_,i,m,r in candidates],
        exact_tensor_factorizations=True,valid_inputs=N,all_basis_inputs=1<<W,
        all_branches_certified=True,exact_phase_equality_to_integer_formula=True,
        inherited_relative_tolerance_ratio=str(RATIO),
        sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(receipt,f,indent=2)
    print(json.dumps(receipt),flush=True)
