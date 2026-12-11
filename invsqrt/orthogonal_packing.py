"""INV-023: orthogonal Boolean packing and exact live-register quotient.

All truth-table tests are on all 2^22 clean input assignments. The graph
coloring is a heuristic synthesis choice; the identities are exact.
"""
from affine_quotient import *

def orthogonal_groups(words,descending):
    u,s=normalize_values()
    rows=u>>R;z=(u&(L-1)).astype(np.int64)
    y=fs(fv(z))
    table=np.zeros((256,3),dtype=np.uint64)
    for i,a in CT.items():table[i]=a
    result=[]
    for word,Pv in zip(words,(z,y)):
        l=word['l'];A=table[rows,l]<<s.astype(np.uint64)
        ab=[pack((A>>i)&1) for i in range(CW[l])]
        pb=[pack((Pv>>j)&1) for j in range(R if l==1 else FM)]
        cols={}
        for w,i,j in word['terms']:
            p=ab[i]&pb[j]
            assert p
            cols.setdefault(w,[]).append((i,j,p))
        groups=[]
        for w,terms in sorted(cols.items()):
            # Color the intersection graph by first fit; try both orders.
            if descending:terms.sort(key=lambda t:-t[2].bit_count())
            parts=[]
            for i,j,p in terms:
                for k,(union,members) in enumerate(parts):
                    if not union&p:
                        parts[k]=(union|p,members+[(i,j)]);break
                else:parts.append((p,[(i,j)]))
            groups.extend((w,tuple(members)) for _,members in parts)
        assert sum(len(g) for _,g in groups)==len(word['terms'])
        result.append(dict(word,groups=groups))
    return result

def packed_batch(c,A,Z,groups,first,exponent,sign):
    bins={};nextq=first;prepared=[]
    for w,members in groups:
        q=nextq;nextq+=1
        for i,j in members:c.add('CCX',A[i],Z[j],q)
        prepared.append((q,members));bins.setdefault(w,[]).append(q)
    start=len(c.ops)
    for w in range(min(bins),exponent):
        col=bins.setdefault(w,[])
        while len(col)>=3:
            a,b,d=col[:3];del col[:3];t=nextq;nextq+=1
            compress(c,a,b,d,t);col.append(a)
            bins.setdefault(w+1,[]).append(t)
    prep=c.ops[start:]
    for w,col in sorted(bins.items()):
        for q in col:phase_angle(c,q,sign*(1<<w),1<<exponent)
    c.ops.extend(reversed(prep))
    for q,members in reversed(prepared):
        # t = XOR of products, so one HMR plus the quadratic correction.
        c.ops.append(('HMR',q,0))
        for i,j in members:c.ops.append(('CZIF',A[i],Z[j],0))

def build_packed(words,plans):
    c=Circuit();norm=Normalizer(0).build()
    for op in norm.ops:c.add(*op)
    Z=list(range(R));Y=list(range(BASE,BASE+FM))
    temp=list(range(BASE+FM,BASE+2*FM));carry=BASE+2*FM
    for l in range(3):
        if l==2:
            start=len(c.ops);fold(c,Z);folded_square(c,Z[:-1],Y,temp,carry);sq=c.ops[start:]
        first=BASE if l<2 else BASE+FM
        A=list(range(first,first+CW[l]))
        qrom_center(c,l,A)
        start=len(c.ops);shift(c,A);shift_ops=c.ops[start:]
        if l==0:
            for i,a in enumerate(A):phase_angle(c,a,1<<i,1<<(SCALES[0]+10))
        else:
            word=words[l-1];Pv=Z if l==1 else Y
            sign=-1 if l==1 else 1;exp=word['exponent']
            for w,kind,i in word['direct']:
                phase_angle(c,(A if kind==0 else Pv)[i],sign*(1<<w),1<<exp)
            start=0
            for end in plans[l-1]:
                packed_batch(c,A,Pv,word['groups'][start:end],A[-1]+1,exp,sign)
                start=end
            assert start==len(word['groups'])
        c.ops.extend(reversed(shift_ops));erase_center(c,l,A)
        if l==2:c.ops.extend(reversed(sq))
    c.ops.extend(reversed(norm.ops))
    return c

def select_packed(words,margin,fixed):
    first=[BASE+CW[1],BASE+FM+CW[2]]
    options=[segment_options(w['groups'],w['exponent'],90-f) for w,f in zip(words,first)]
    best=None
    for Q in range(max(fixed['Q'],max(first)+1),91):
        for gamma in (6.5,7.5,8.5,9.5):
            out=[partition(o,Q-f,gamma) for o,f in zip(options,first)]
            if any(v is None for v in out):continue
            ccx=fixed['CCX'];r=fixed['R'];t=fixed['T']
            for w,(_,v) in zip(words,out):
                ccx+=v[0]+len(w['terms'])-len(w['groups']);r+=v[1];t+=v[2]
                dr,dt=classes([a[0] for a in w['direct']],w['exponent'])
                r+=dr;t+=dt
            price=(.56*log2(r/(pi*margin))+5.3)/4
            score=Q*(ccx+t/4+r*price)
            if best is None or score<best[0]:best=(score,[v[0] for v in out],Q)
    assert best is not None
    return best

def compact(c,alias):
    """Pinned input wires, lazy materialization, exact copy-on-write.
    A physical slot is free iff no owner remains and its truth table is zero.
    The mapping is static across measurement branches.
    """
    size=1<<W;mask=(1<<size)-1
    x=np.arange(size,dtype=np.uint32);n=c.summary()['qubits']
    init=[pack((x>>i)&1) for i in range(W)]
    loc=list(range(W))+[None]*(n-W)
    val=init.copy();owners=[{i} for i in range(W)]
    out=Circuit();stats=Counter()
    def alloc():
        for i in range(W,len(val)):
            if not owners[i]:
                assert val[i]==0
                return i
        val.append(0);owners.append(set());return len(val)-1
    def read(i):
        p=loc[i];return 0 if p is None else val[p]
    def detach(i):
        p=loc[i]
        if p is not None:
            owners[p].remove(i);loc[i]=None
            assert owners[p] or val[p]==0
    def attach(i,p):
        assert loc[i] is None
        loc[i]=p;owners[p].add(i)
    def emit_delta(op,args,p,d):
        if d==mask:out.add('X',p);return
        if op=='CX':
            a=loc[args[0]];assert a is not None and a!=p
            out.add('CX',a,p)
        else:
            assert op=='CCX'
            a,b=(loc[j] for j in args[:2])
            assert a is not None and b is not None and p not in (a,b)
            if a==b:out.add('CX',a,p)
            else:out.add('CCX',a,b,p)
    def hmr(p,j):
        assert p>=W
        out.used.add(p);out.ops.append(('HMR',p,j))
    def czif(a,b,j):
        assert a!=b
        out.used.update((a,b));out.ops.append(('CZIF',a,b,j))
    for op,*v in c.ops:
        if op in ('X','CX','CCX'):
            t=v[-1]
            d=mask if op=='X' else read(v[0]) if op=='CX' else read(v[0])&read(v[1])
            if not d:stats['zero_delta']+=1;continue
            old=read(t);new=old^d;p=loc[t]
            if t<W:
                assert p==t
                # Preserve other logical owners before modifying pinned input.
                other=owners[p]-{t}
                if other:
                    q=alloc();out.add('CX',p,q);val[q]=old
                    for j in list(other):detach(j);attach(j,q)
                    stats['copy_on_write']+=1
                emit_delta(op,v,p,d);val[p]=new
                continue
            existing=None
            if alias and new:
                existing=next((j for j,a in enumerate(val) if j!=p and owners[j] and a==new),None)
            if p is None or len(owners[p])>1:
                if p is not None:detach(t)
                if not new:continue
                if existing is not None:
                    attach(t,existing);stats['alias_hits']+=1;continue
                q=alloc()
                if old:
                    out.add('CX',p,q);val[q]=old;stats['copy_on_write']+=1
                emit_delta(op,v,q,d);val[q]=new;attach(t,q)
            else:
                emit_delta(op,v,p,d);val[p]=new
                if not new:
                    detach(t);stats['released_zero']+=1
                elif existing is not None:
                    out.add('CX',existing,p);val[p]=0
                    detach(t);attach(t,existing);stats['alias_hits']+=1
        elif op=='HMR':
            t,j=v;assert t>=W;p=loc[t]
            if p is None:
                # Preserve the measurement outcome variable even for zero.
                q=alloc();hmr(q,j)
            elif len(owners[p])>1:
                q=alloc();out.add('CX',p,q);hmr(q,j)
                detach(t);stats['measurement_copies']+=1
            else:
                hmr(p,j);val[p]=0;detach(t)
        elif op=='CZIF':
            a,b,j=v
            if not read(a)&read(b):continue
            p,q=loc[a],loc[b]
            if p==q:
                # Same predicate twice: materialize a second copy for CZ.
                r=alloc();out.add('CX',p,r);czif(p,r,j);out.add('CX',p,r)
            else:czif(p,q,j)
        elif op=='Z_POW':
            a,k=v
            if read(a):out.ops.append(('Z_POW',loc[a],k))
        else:raise ValueError(op)
    assert [read(i) for i in range(W)]==init
    assert all(read(i)==0 for i in range(W,n))
    assert not any(val[W:])
    return out,dict(stats)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='orthogonal.kmx')
    p.add_argument('--receipt',default='orthogonal-receipt.json')
    args=p.parse_args()
    cert,_,_=centered_bound(FH);margin=float((1-cert)/F(D*2048))
    words=support_center();_,plans,_=select_center(words,margin)
    raw=build_center(words,plans)
    baseops,_,_=replay_cert(raw,True);base=Circuit();base.used=raw.used.copy();base.ops=baseops
    old=cost_proxy(base,baseops,margin)
    core=build_center(words);coreops,_,_=replay_cert(core,True);core.ops=coreops
    fixed=cost_proxy(core,coreops,margin)
    candidates=[(old['score_proxy'],'INV-021',base,old,{})]
    for desc in (False,True):
        packed=orthogonal_groups(words,desc)
        _,plans,cap=select_packed(packed,margin,fixed)
        c=build_packed(packed,plans);ops,_,_=replay_cert(c,True);c.ops=ops
        row=cost_proxy(c,ops,margin)
        stats=dict(groups=[len(w['groups']) for w in packed],products=[len(w['terms']) for w in packed],Q_cap=cap)
        candidates.append((row['score_proxy'],'orthogonal_'+str(desc),c,row,stats))
    # Compact baseline and both packing variants, with and without aliasing.
    for _,name,c,_,st in list(candidates):
        for alias in (False,True):
            d,s=compact(c,alias);row=cost_proxy(d,d.ops,margin)
            candidates.append((row['score_proxy'],name+'_compact_'+str(alias),d,row,dict(st,**s)))
    # Also retain the INV-022 optimization of the same centered parent.
    d,r=optimize(raw,margin);row=cost_proxy(d,d.ops,margin)
    candidates.append((row['score_proxy'],'INV-022_centered',d,row,r['relations']))
    for alias in (False,True):
        e,s=compact(d,alias);row=cost_proxy(e,e.ops,margin)
        candidates.append((row['score_proxy'],'INV-022_centered_compact_'+str(alias),e,row,s))
    _,name,c,row,st=min(candidates,key=lambda x:x[0])
    # Exact phase collection may exploit newly packed predicates.
    ops,s=collect(c);d=Circuit();d.used=c.used.copy();d.ops=ops
    collected=cost_proxy(d,ops,margin)
    if collected['score_proxy']<row['score_proxy']:
        c=d;row=collected;name+='_collected';st=dict(st,**s)
    # Certify the selected emitted program, all inputs and all outcomes.
    planes=[0]*64
    exact_phase(base,planes,1);exact_phase(c,planes,-1)
    assert not any(planes)
    assert row['score_proxy']<old['score_proxy']
    save_ops(c.ops,args.out)
    receipt=dict(mode=name,baseline=old,selected=row,relations=st,
        alternatives=[dict(mode=n,**r,relations=s) for _,n,_,r,s in candidates],
        all_basis_inputs=1<<W,all_branches_certified=True,exact_phase_equality=True,
        inherited_certified_ratio=float(cert),sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(receipt,f,indent=2)
    print(json.dumps(receipt),flush=True)
