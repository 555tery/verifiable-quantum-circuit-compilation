"""INV-017: Boolean basis change, complementary prefixes and padding reuse."""
from quadratic_qrom import *

def complementary_qrom(c,l,A):
    # The upper ten bits are zero until the scale shift. They serve
    # as prefix workspace without increasing the live register width.
    n=WIDTHS[l]-10;flags=A[n:n+W-R]
    controls=list(range(W-1,R-1,-1))
    assert len(flags)==len(controls)
    def valid(p,d):
        return (p+1)*2**(len(controls)-d)>2**K
    def visit(d,p):
        if d==len(controls):
            val=TABLE[p][l]
            assert val.bit_length()<=n
            for j in range(val.bit_length()):
                if val>>j&1:c.add('CX',flags[-1],A[j])
            return
        i=controls[d];t=flags[d]
        op=('CX',i,t) if d==0 else ('CCX',flags[d-1],i,t)
        toggle=('X',t) if d==0 else ('CX',flags[d-1],t)
        c.add(*op)
        if valid(2*p+1,d+1):visit(d+1,2*p+1)
        if valid(2*p,d+1):
            c.add(*toggle);visit(d+1,2*p);c.add(*toggle)
        c.add(*op)
    visit(0,0)

def anf(l):
    vals=[TABLE.get(i,[0,0,0])[l] for i in range(256)]
    for bit in range(8):
        for i in range(256):
            if i>>bit&1:vals[i]^=vals[i^(1<<bit)]
    # At high-half=0 the table is identically zero, so no high constant.
    assert not any(vals[:16])
    for i in range(256):
        y=0;s=i
        while True:
            y^=vals[s]
            if s==0:break
            s=(s-1)&i
        assert y==TABLE.get(i,[0,0,0])[l]
    return vals

def monomials(c,inputs,work,const=False):
    a={}
    if const:
        a[0]=next(work);c.add('X',a[0])
    for i,q in enumerate(inputs):a[1<<i]=q
    for m in range(1,1<<len(inputs)):
        if m.bit_count()<2:continue
        bit=m&-m;a[m]=next(work)
        c.add('CCX',a[m^bit],a[bit],a[m])
    return a

def erase_anf(c,l,A):
    # 11 nonlinear monomials per half, plus one constant wire.
    # The coefficient itself has been measured, so all are clean.
    assert len(A)>=23
    for j,q in enumerate(A):c.ops.append(('HMR',q,j+1))
    start=len(c.ops);work=iter(A)
    low=monomials(c,list(range(R,R+4)),work,True)
    high=monomials(c,list(range(R+4,W)),work)
    prep=c.ops[start:]
    vals=anf(l)
    for m,v in enumerate(vals):
        if not v:continue
        L=low[m&15];H=high[m>>4]
        for j in range(v.bit_length()):
            if v>>j&1:c.ops.append(('CZIF',L,H,j+1))
    c.ops.extend(reversed(prep))

def build_basis():
    c=Circuit();norm=Normalizer(0).build()
    for op in norm.ops:c.add(*op)
    Z=list(range(R));Y=list(range(BASE,BASE+2*R))
    sqtemp=list(range(BASE+2*R,BASE+4*R));carry=BASE+4*R
    for l in range(3):
        if l==2:
            start=len(c.ops);square(c,Z,Y,sqtemp,carry);square_ops=c.ops[start:]
        first=BASE if l<2 else BASE+2*R
        A=list(range(first,first+WIDTHS[l]))
        complementary_qrom(c,l,A)
        start=len(c.ops);shift(c,A);shift_ops=c.ops[start:]
        product_phase(c,A,Z if l==1 else Y,l,A[-1]+1)
        c.ops.extend(reversed(shift_ops));erase_anf(c,l,A)
        if l==2:c.ops.extend(reversed(square_ops))
    c.ops.extend(reversed(norm.ops))
    return c

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='basis.kmx')
    p.add_argument('--receipt',default='basis-receipt.json')
    args=p.parse_args()
    base=build_split();cert=certificate(base)
    base_ops,base_rot,base_erase=replay_cert(base,True)
    c=build_basis();ops,rot,erased=replay_cert(c,True)
    assert rot==base_rot
    c.ops=ops
    _,again,_=replay_cert(c,False);assert again==base_rot
    counts=Counter(o[0] for o in ops);old=Counter(o[0] for o in base_ops)
    q=c.summary()['qubits'];oldq=base.summary()['qubits']
    assert q<oldq and counts['CCX']<old['CCX']
    save_ops(ops,args.out)
    stats=dict(**cert,all_basis_inputs=1<<W,all_branches_certified=True,
        qubits=q,base_INV016_Q=oldq,base_INV016_CCX=old['CCX'],
        new_CCX=counts['CCX'],removed_CCX=old['CCX']-counts['CCX'],
        local_erasure_count=erased,base_local_erasure_count=base_erase,
        gate_counts=dict(counts),sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(stats,f,indent=2)
    print(json.dumps(stats),flush=True)
