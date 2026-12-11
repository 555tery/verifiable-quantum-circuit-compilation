"""INV-033: exact minimum rank basis and batched synthesis of its factors."""
from output_basis_tensor import *

def minimum_basis(mats):
    w=len(mats);assert w<=12
    nr=len(mats[0]);cur=[0]*nr;prev=0
    buckets=[[] for _ in range(nr+1)]
    for x in range(1,1<<w):
        g=x^(x>>1);j=(g^prev).bit_length()-1;prev=g
        cur=[a^b for a,b in zip(cur,mats[j])]
        buckets[mat_rank(cur)].append(g)
    piv={};rows=[];profile=[]
    for r,group in enumerate(buckets):
        added=0
        for g in group:
            v=g
            while v:
                p=v.bit_length()-1
                if p not in piv:
                    piv[p]=v;rows.append(g);added+=1;break
                v^=piv[p]
        profile.append(added)
        if len(rows)==w:break
    assert len(rows)==w
    return rows,profile

def exact_plan(table,low):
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
    def matrices(a):
        return [tuple(sum(((a[i][j]>>b)&1)<<(j-1) for j in range(1,h))
                      for i in range(1,n)) for b in range(w)]
    mats=matrices(a);before=sum(map(mat_rank,mats))
    rows,profile=minimum_basis(mats)
    cost=sum(r*d for r,d in enumerate(profile))
    aa=[[sum(((v&row).bit_count()%2)<<j for j,row in enumerate(rows)) for v in x] for x in a]
    new=matrices(aa);assert sum(map(mat_rank,new))==cost
    # Gaussian elimination C -> I gives the inverse coordinate map.
    c=rows.copy();inverse=[]
    def add(src,dst):
        c[dst]^=c[src];inverse.append((src,dst))
    for j in range(w):
        p=next(i for i in range(j,w) if c[i]>>j&1)
        if p!=j:add(p,j);add(j,p);add(p,j)
        for i in range(w):
            if i!=j and c[i]>>j&1:add(j,i)
    assert c==[1<<i for i in range(w)]
    fs=[outer_factors(mat) for mat in new]
    for i in range(n):
        for j in range(h):
            value=0;ii=i
            while True:
                jj=j
                while True:
                    value^=aa[ii][jj]
                    if not jj:break
                    jj=(jj-1)&j
                if not ii:break
                ii=(ii-1)&i
            for src,dst in inverse:value^=((value>>src)&1)<<dst
            assert value==table[lift(i,low)|lift(j,high)]
    merged={}
    for bit,pairs in enumerate(fs):
        for g,f in pairs:merged[g,f]=merged.get((g,f),0)^(1<<bit)
    grouped={}
    for (g,f),word in merged.items():
        if word:grouped.setdefault(f,[]).append((g,word))
    scratch=n+h-2-m
    met=dict(low=list(low),high=list(high),rank_before=before,rank_after=cost,
             exact_minimum=True,profile=profile,rank_one_pairs=sum(map(len,grouped.values())),
             distinct_high_forms=len(grouped),changes=len(inverse),scratch=scratch,
             estimate=scratch+cost)
    return (met,low,high,aa,fs,list(reversed(inverse))),grouped

def batch_workspace(k,h,batch):
    low=(1<<k)-1-k
    h1=h//2;h2=h-h1
    correction=(1<<h1)-h1+(1<<h2)-h2
    # shared region contains batch outputs, high DFS stack and product bit,
    # or the split correction basis after those outputs have been measured.
    return low+max(batch+h,correction)

def batch_estimate(plan,groups,batch):
    met,low,high,a,fs,changes=plan
    k=len(low);h=len(high)
    n=(len(groups)+batch-1)//batch
    h1=h//2;h2=h-h1
    corr=(1<<h1)-1-h1+(1<<h2)-1-h2
    return ((1<<k)-1-k+n*((1<<h)-1-h+corr)+met['rank_one_pairs'])

def batch_load(c,outputs,r,plan,groups,batch,work):
    met,low,high,a,fs,changes=plan
    k=len(low);h=len(high);w=len(outputs)
    assert len(work)>=batch_workspace(k,h,batch)
    it=iter(work);start=len(c.ops)
    U0=monomials(c,[r+i for i in low],it)
    prep=c.ops[start:];shared=list(it)
    def fan(word,t):
        while word:
            b=word&-word;word^=b;j=b.bit_length()-1
            if t is None:c.add('X',outputs[j])
            else:c.add('CX',t,outputs[j])
    fan(a[0][0],None)
    for i in range(1,1<<k):fan(a[i][0],U0[i])
    forms=sorted(groups)
    chunks=[forms[i:i+batch] for i in range(0,len(forms),batch)] or [[]]
    for bi,chunk in enumerate(chunks):
        A=shared[:len(chunk)]
        flags=shared[batch:batch+h-1];tmp=shared[batch+h-1]
        # Stream high monomials once for this group of linear forms.
        def visit(mask,H,j,depth):
            if mask:
                for f,q in zip(chunk,A):
                    if f>>(mask-1)&1:c.add('CX',H,q)
                if bi==0:fan(a[0][mask],H)
            for i in range(j,h):
                n=mask|(1<<i);q=r+high[i]
                if H is None:visit(n,q,i+1,depth)
                else:
                    t=flags[depth]
                    c.add('CCX',H,q,t);visit(n,t,i+1,depth+1)
                    c.ops.append(('HMR',t,0));c.ops.append(('CZIF',H,q,0))
        visit(0,None,0,0)
        for f,q in zip(chunk,A):
            for g,word in groups[f]:
                qs=[U0[i+1] for i in range(g.bit_length()) if g>>i&1]
                p=qs[0]
                for x in qs[1:]:c.add('CX',x,p)
                if word.bit_count()==1:c.add('CCX',p,q,outputs[word.bit_length()-1])
                else:
                    c.add('CCX',p,q,tmp);fan(word,tmp)
                    c.ops.append(('HMR',tmp,0));c.ops.append(('CZIF',p,q,0))
                for x in reversed(qs[1:]):c.add('CX',x,p)
        # Erase arbitrary high forms using their exact ANF split into
        # two smaller monomial bases. Reuse now-clean batch storage.
        for j,q in enumerate(A):c.ops.append(('HMR',q,100+j))
        start=len(c.ops);it2=iter(shared);h1=h//2
        B0=monomials(c,[r+i for i in high[:h1]],it2,True)
        B1=monomials(c,[r+i for i in high[h1:]],it2,True)
        eraseprep=c.ops[start:]
        for j,f in enumerate(chunk):
            for s in range(1,1<<h):
                if f>>(s-1)&1:c.ops.append(('CZIF',B0[s&((1<<h1)-1)],B1[s>>h1],100+j))
        c.ops.extend(reversed(eraseprep))
    for src,dst in reversed(changes):c.add('CX',outputs[src],outputs[dst])
    c.ops.extend(reversed(prep))

def run(margin):
    ds=(2,3,4);h1,h2=13,14;data=domain()
    table={r:fit(r,dat,ds,h1,h2) for r,dat in data.items()}
    assert all(v is not None for v in table.values());del data
    words=words_for(table,ds,h1,h2)
    result=[];saved=jc.qrom_center
    with table_context(table,ds):
        tab=[CT.get(i,[0,0,0])[2] for i in range(256)]
        options=[exact_plan(tab,low) for k in (3,4) for low in combinations(range(8),k)]
        for k in (3,4):
            p,g=min((x for x in options if len(x[0][1])==k),key=lambda x:x[0][0]['rank_after'])
            print(json.dumps(dict(exact_best=p[0],partitions=sum(len(x[0][1])==k for x in options))),flush=True)
        choices=[]
        for k in (3,4):
            sub=[x for x in options if len(x[0][1])==k]
            p,g=min(sub,key=lambda x:x[0][0]['estimate'])
            choices.append((p,g,0))
            for batch in (4,8,12,16,24):
                p,g=min(sub,key=lambda x:batch_estimate(x[0],x[1],batch))
                choices.append((p,g,batch))
        # Compare actual full circuit costs, including workspace.
        for plan,groups,batch in choices:
            def loader(c,l,A):
                if l!=2:saved(c,l,A);return
                n=CW[l]-10
                need=batch_workspace(len(plan[1]),len(plan[2]),batch) if batch else plan[0]['scratch']
                work=list(range(A[n],A[n]+max(10,need)))
                if batch:batch_load(c,A[:n],R,plan,groups,batch,work)
                else:tensor_load(c,A[:n],R,plan,work)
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
    p.add_argument('--out',default='minimum-rank-basis.kmx')
    p.add_argument('--receipt',default='minimum-rank-basis-receipt.json')
    args=p.parse_args()
    margin=float((1-RATIO)/F(D*2048))*0.999
    table,rows=run(margin);rows.sort(key=lambda t:t[0])
    candidates=[]
    # Ensure at least one batched and one fully resident candidate.
    for batched in (False,True):
        _,raw,info,_=min((x for x in rows if bool(x[2]['batch'])==batched),key=lambda x:x[0])
        for c,mode,row in compile_variants(raw,margin):
            candidates.append((row['score_proxy'],c,info,mode,row))
    _,c,info,mode,row=min(candidates,key=lambda x:x[0])
    certify_table(c,table,13,14)
    save_ops(c.ops,args.out)
    receipt=dict(mode=mode,selected=row,architecture=info,
        alternatives=[dict(architecture=i,mode=m,**r) for _,_,i,m,r in candidates],
        exact_minimum_rank_basis=True,valid_inputs=N,all_basis_inputs=1<<W,
        all_branches_certified=True,exact_phase_equality_to_integer_formula=True,
        inherited_relative_tolerance_ratio=str(RATIO),
        sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(receipt,f,indent=2)
    print(json.dumps(receipt),flush=True)
