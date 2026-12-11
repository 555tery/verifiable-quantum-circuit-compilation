"""INV-019: exact weighted phase compression by reversible full adders.
Search a restricted grouping architecture, preserve full phase exactly.
"""
from filtered_square import *
from math import pi,log2

def compress(c,a,b,d,t):
    # a becomes parity, t becomes majority. b,d carry affine garbage.
    # majority=a XOR ((a XOR b) AND (a XOR d)).
    c.add('CX',a,b);c.add('CX',a,d)
    c.add('CCX',b,d,t);c.add('CX',a,t)
    c.add('CX',b,a);c.add('CX',d,a)

def batch_phase(c,pairs,first,weight,den,sign):
    start=len(c.ops)
    bins={0:[]};nextq=first
    for a,b in pairs:
        t=nextq;nextq+=1
        c.add('CCX',a,b,t);bins[0].append(t)
    for k in range(len(pairs).bit_length()+1):
        col=bins.setdefault(k,[])
        while len(col)>=3:
            a,b,d=col[:3];del col[:3]
            t=nextq;nextq+=1
            compress(c,a,b,d,t);col.append(a)
            bins.setdefault(k+1,[]).append(t)
    prep=c.ops[start:]
    for k,col in sorted(bins.items()):
        for q in col:
            phase_angle(c,q,sign*(1<<(weight+k)),den)
    c.ops.extend(reversed(prep))

def grouped_phase(c,A,Z,l,first,limit):
    if l==0:
        product_phase(c,A,Z,l,first);return
    den=1<<(B+10+(R if l==1 else M))
    sign=-1 if l==1 else 1
    cols={}
    for i,a in enumerate(A):
        for j,z in enumerate(Z):
            assert den<=U
            if (1<<(i+j))*U//den%U:
                cols.setdefault(i+j,[]).append((a,z))
    for k,pairs in sorted(cols.items()):
        while pairs:
            n=max(n for n in (1,3,7,15) if n<=limit and n<=len(pairs))
            batch_phase(c,pairs[:n],first,k,den,sign)
            pairs=pairs[n:]

def build_grouped(limit):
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
        grouped_phase(c,A,Z if l!=2 else Y,l,A[-1]+1,limit)
        c.ops.extend(reversed(shift_ops));erase_anf(c,l,A)
        if l==2:c.ops.extend(reversed(sq))
    c.ops.extend(reversed(norm.ops))
    return c

def add_phase(planes,p,v):
    # Exact modulo 2^64 bit-sliced addition on all 2^22 assignments.
    v%=U
    if not v or not p:return
    neg=v>U//2
    v=U-v if neg else v
    while v:
        bit=v&-v;v-=bit;k=bit.bit_length()-1
        carry=p
        while carry and k<64:
            prev=planes[k];planes[k]=prev^carry
            carry=carry&(prev^(-1)) if neg else carry&prev
            k+=1

def exact_phase(c,planes,sign=1):
    size=1<<W;mask=(1<<size)-1
    x=np.arange(size,dtype=np.uint32)
    q=c.summary()['qubits']
    init=[pack((x>>i)&1) for i in range(W)]+[0]*(q-W)
    wires=init.copy();pending={}
    for op,*v in c.ops:
        if op=='X':wires[v[0]]^=mask
        elif op=='CX':wires[v[1]]^=wires[v[0]]
        elif op=='CCX':wires[v[2]]^=wires[v[0]]&wires[v[1]]
        elif op=='HMR':
            t,j=v
            assert not pending.get(j,0) and t>=W
            pending[j]=wires[t];wires[t]=0
        elif op=='CZIF':
            a,b,j=v;assert j in pending
            pending[j]^=wires[a]&wires[b]
        elif op=='Z_POW':add_phase(planes,wires[v[0]],sign*v[1])
        else:raise ValueError(op)
    assert wires==init and not any(pending.values())

def test_compressor():
    # Exhaustive truth-table proof of the emitted six-gate macro.
    c=Circuit();compress(c,0,1,2,3)
    x=np.arange(8,dtype=np.uint64);mask=255
    init=[pack((x>>i)&1) for i in range(3)]+[0]
    state=init.copy();replay(c.ops,state,mask)
    count=sum(((x>>i)&1) for i in range(3))
    assert state[0]==pack(count&1) and state[3]==pack(count>>1)
    replay(reversed(c.ops),state,mask);assert state==init

def cost_proxy(c,ops,margin):
    counts=Counter(o[0] for o in ops)
    angles=[o[2]%U for o in ops if o[0]=='Z_POW']
    Rg=sum(v%(U//8)!=0 for v in angles)
    T=sum(v%(U//4)!=0 and v%(U//8)==0 for v in angles)
    q=c.summary()['qubits']
    price=(.56*log2(Rg/(pi*margin))+5.3)/4 if Rg else 0
    return dict(Q=q,CCX=counts['CCX'],R=Rg,T=T,score_proxy=q*(counts['CCX']+T/4+Rg*price),gate_counts=dict(counts))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='compressed.kmx')
    p.add_argument('--receipt',default='compressed-receipt.json')
    args=p.parse_args()
    test_compressor()
    base=build_filtered();base_ops,_,_=replay_cert(base,True);base.ops=base_ops
    cert,_=bound(H,1252)
    # Conservative common lower bound on absolute phase slack.
    margin=float((1-cert)/F(D*2048))
    old=cost_proxy(base,base_ops,margin);best=(old['score_proxy'],1,base,old)
    hist=[dict(limit=1,**old)]
    for limit in (3,7,15):
        c=build_grouped(limit);ops,_,_=replay_cert(c,True);c.ops=ops
        row=cost_proxy(c,ops,margin);hist.append(dict(limit=limit,**row))
        if row['score_proxy']<best[0]:best=(row['score_proxy'],limit,c,row)
    _,limit,c,row=best
    # Compare exact phase integers, not hashes or numerical tolerances.
    planes=[0]*64
    exact_phase(base,planes,1);exact_phase(c,planes,-1)
    assert not any(planes)
    assert limit>1 and row['R']<old['R']
    save_ops(c.ops,args.out)
    stats=dict(selected_limit=limit,baseline=old,selected=row,history=hist,
        all_basis_inputs=1<<W,all_branches_certified=True,exact_phase_equality=True,
        inherited_certified_ratio=float(cert),sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(stats,f,indent=2)
    print(json.dumps(stats),flush=True)
