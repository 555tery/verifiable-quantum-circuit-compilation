"""INV-022: affine-span quotient synthesis and global phase collection.

A projected Boolean evaluation is only a fast candidate generator.
Every proposed relation is verified on ALL 2^22 input assignments.
"""
from folded_residual import *
from random import Random

def linear_rep(p,ps,wires,sigs,target,mask,smask):
    # Find an affine representation using live wires other than target.
    # Row elimination in a small projection, followed by exact verification.
    basis={}
    def insert(v,comb):
        while v:
            k=v.bit_length()-1
            if k not in basis:
                basis[k]=(v,comb);return
            b,c=basis[k];v^=b;comb^=c
    insert(smask,1<<len(wires))
    for j,s in enumerate(sigs):
        if j!=target and s:insert(s,1<<j)
    v=ps;comb=0
    while v:
        k=v.bit_length()-1
        if k not in basis:return None
        b,c=basis[k];v^=b;comb^=c
    actual=0
    for j in range(len(wires)+1):
        if comb>>j&1:actual^=mask if j==len(wires) else wires[j]
    return comb if actual==p else None

def reduce_affine(c):
    size=1<<W;mask=(1<<size)-1
    x=np.arange(size,dtype=np.uint32);q=c.summary()['qubits']
    init=[pack((x>>i)&1) for i in range(W)]+[0]*(q-W)
    wires=init.copy()
    # Deterministic projection independent of the verifier. All rewrites
    # require exact full-domain equality, regardless of this projection.
    rng=Random(2201);sample=list(range(32))+rng.sample(range(32,size),992)
    smask=(1<<len(sample))-1
    sigs=[sum(((x>>j)&1)<<i for i,x in enumerate(sample)) for j in range(W)]+[0]*(q-W)
    pending={};out=[];stats=Counter()
    for op,*v in c.ops:
        if op=='X':
            a=v[0];wires[a]^=mask;sigs[a]^=smask
        elif op=='CX':
            a,t=v
            wires[t]^=wires[a];sigs[t]^=sigs[a]
        elif op=='CCX':
            a,b,t=v;p=wires[a]&wires[b];ps=sigs[a]&sigs[b]
            rep=None
            if p==0:rep=0;stats['zero_product']+=1
            elif p==mask:rep=1<<q;stats['constant_product']+=1
            else:
                j=next((j for j,z in enumerate(wires) if j!=t and z==p),None)
                if j is not None:rep=1<<j;stats['single_wire_product']+=1
                else:
                    rep=linear_rep(p,ps,wires,sigs,t,mask,smask)
                    if rep is not None:stats['affine_span_product']+=1
            wires[t]^=p;sigs[t]^=ps
            if rep is not None:
                for j in range(q):
                    if rep>>j&1:out.append(('CX',j,t))
                if rep>>q&1:out.append(('X',t))
                continue
        elif op=='HMR':
            t,j=v
            assert not pending.get(j,0) and t>=W
            pending[j]=wires[t];wires[t]=0;sigs[t]=0
        elif op=='CZIF':
            a,b,j=v;assert j in pending
            pending[j]^=wires[a]&wires[b]
        elif op=='Z_POW':pass
        else:raise ValueError(op)
        out.append((op,*v))
    assert wires==init and not any(pending.values())
    return out,dict(stats)

def collect(c):
    size=1<<W;mask=(1<<size)-1
    x=np.arange(size,dtype=np.uint32);q=c.summary()['qubits']
    init=[pack((x>>i)&1) for i in range(W)]+[0]*(q-W)
    wires=init.copy();pending={};groups={};constant=0;count=0
    for i,(op,*v) in enumerate(c.ops):
        if op=='X':wires[v[0]]^=mask
        elif op=='CX':wires[v[1]]^=wires[v[0]]
        elif op=='CCX':wires[v[2]]^=wires[v[0]]&wires[v[1]]
        elif op=='HMR':
            t,j=v;assert not pending.get(j,0) and t>=W
            pending[j]=wires[t];wires[t]=0
        elif op=='CZIF':
            a,b,j=v;assert j in pending
            pending[j]^=wires[a]&wires[b]
        elif op=='Z_POW':
            a,angle=v;pred=wires[a];count+=1
            if not pred:continue
            if pred==mask:constant=(constant+angle)%U;continue
            other=pred^mask;key=min(pred,other);neg=pred!=key
            if key not in groups:groups[key]=[i,a,neg,0]
            groups[key][3]=(groups[key][3]+(-angle if neg else angle))%U
            if neg:constant=(constant+angle)%U
        else:raise ValueError(op)
    assert wires==init and not any(pending.values())
    replacements={}
    for i,a,neg,angle in groups.values():
        if neg:
            constant=(constant+angle)%U
            angle=(-angle)%U
        if angle:replacements[i]=('Z_POW',a,angle)
    out=[]
    # Preserve the global phase: it is observable by the benchmark.
    if constant:out.extend([('X',W),('Z_POW',W,constant),('X',W)])
    for i,o in enumerate(c.ops):
        if o[0]!='Z_POW':out.append(o)
        elif i in replacements:out.append(replacements[i])
    return out,dict(original_phase_terms=count,distinct_nonconstant_predicates=len(groups),
                    collected_phase_terms=sum(o[0]=='Z_POW' for o in out),global_phase=constant)

def optimize(raw,margin):
    # Use linear reductions BEFORE local measurement erasure.
    baseops,_,_=replay_cert(raw,True)
    base=Circuit();base.used=raw.used.copy();base.ops=baseops
    variants=[(base,'baseline',{})]
    for source,label in [(raw,'before_erasure'),(base,'after_erasure')]:
        ops,a=reduce_affine(source)
        c=Circuit();c.used=raw.used.copy();c.ops=ops
        ops,_,_=replay_cert(c,True);c.ops=ops
        ops,b=collect(c);c.ops=ops
        variants.append((c,label,dict(**a,**b)))
    ops,b=collect(base)
    c=Circuit();c.used=raw.used.copy();c.ops=ops
    variants.append((c,'phase_collection_only',b))
    rows=[]
    for c,label,s in variants:
        row=cost_proxy(c,c.ops,margin)
        rows.append((row['score_proxy'],label,c,row,s))
    best=min(rows,key=lambda a:a[0])
    _,label,c,row,s=best
    # Exact modulo 2^64 phase equality, all measurement outcomes and
    # restoration, including the global phase, for the actual emitted stream.
    planes=[0]*64
    exact_phase(base,planes,1);exact_phase(c,planes,-1)
    assert not any(planes)
    return c,dict(mode=label,baseline=rows[0][3],selected=row,relations=s,
                  alternatives=[dict(mode=l,**v,relations=r) for _,l,_,v,r in rows])

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='affine-quotient.kmx')
    p.add_argument('--receipt',default='affine-quotient-receipt.json')
    args=p.parse_args()
    # Both earlier approximations are independently certified. Do not mix
    # their phase functions: choose using their own conservative margins.
    cert20,_=bound(H,1252);margin20=float((1-cert20)/F(D*2048))
    words=support();(_,plans,_),_=search(words,margin20)
    raw20=build_weighted(words,plans)
    cert21,_,_=centered_bound(FH);margin21=float((1-cert21)/F(D*2048))
    words=support_center();_,plans,_=select_center(words,margin21)
    raw21=build_center(words,plans)
    candidates=[]
    for name,raw,margin,cert in [('INV-020',raw20,margin20,cert20),('INV-021',raw21,margin21,cert21)]:
        c,result=optimize(raw,margin)
        candidates.append((result['selected']['score_proxy'],name,c,result,float(cert)))
    _,name,c,result,cert=min(candidates,key=lambda a:a[0])
    # At least one real algebraic rewrite is required before benchmarking.
    assert result['selected']['score_proxy']<result['baseline']['score_proxy']
    save_ops(c.ops,args.out)
    stats=dict(parent=name,selected=result,parents=[dict(parent=n,**r) for _,n,_,r,_ in candidates],
        all_basis_inputs=1<<W,all_branches_certified=True,exact_phase_equality_to_parent=True,
        inherited_certified_ratio=cert,sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(stats,f,indent=2)
    print(json.dumps(stats),flush=True)
