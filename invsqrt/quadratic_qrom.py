"""INV-016: quadratic-span erasure of coefficient QROM.

Split the 8-bit address into 4+4. Measure the output word, reconstruct
its Boolean phase using one-hot factors and conditional CZ. Reuse the
erased word as the workspace. Check each outcome symbolically, not by
random sampling, on all 2^22 basis assignments.
"""
from arithmetic_phase import *
from decimal import Decimal,localcontext
from collections import Counter

def address_tree(c,controls,flags,leaf,valid=lambda p,d:True,outputs=None):
    def walk(d,p):
        i=controls[d]
        for b in (0,1):
            child=2*p+b
            if not valid(child,d+1):continue
            last=d+1==len(controls)
            f=outputs[child] if last and outputs is not None else flags[d]
            if not b:c.add('X',i)
            op=('CX',i,f) if d==0 else ('CCX',flags[d-1],i,f)
            c.add(*op)
            if last:
                if leaf is not None:leaf(child,f)
            else:walk(d+1,child)
            if not (last and outputs is not None):c.add(*op)
            if not b:c.add('X',i)
    walk(0,0)

def erase_qrom(c,l,A):
    assert len(A)>=20 and W-R==8
    for j,q in enumerate(A):
        c.ops.append(('HMR',q,j+1))
    low=A[:16];flags=A[16:20]
    start=len(c.ops)
    address_tree(c,list(range(R+3,R-1,-1)),flags,None,outputs=low)
    prep=c.ops[start:]
    def leaf(h,H):
        for k,L in enumerate(low):
            v=TABLE.get(16*h+k,[0,0,0])[l]
            for j in range(v.bit_length()):
                if v>>j&1:c.ops.append(('CZIF',H,L,j+1))
    def valid(p,d):
        return (p+1)*2**(4-d)>4
    address_tree(c,list(range(W-1,R+3,-1)),flags,leaf,valid)
    c.ops.extend(reversed(prep))

def build_split():
    c=Circuit();norm=Normalizer(0).build()
    for op in norm.ops:c.add(*op)
    Z=list(range(R));Y=list(range(BASE,BASE+2*R))
    sqtemp=list(range(BASE+2*R,BASE+4*R));carry=BASE+4*R
    for l in range(3):
        if l==2:
            start=len(c.ops);square(c,Z,Y,sqtemp,carry);square_ops=c.ops[start:]
        first=BASE if l<2 else BASE+2*R
        A=list(range(first,first+WIDTHS[l]))
        flags=list(range(A[-1]+1,A[-1]+1+W-R))
        qrom(c,l,A,flags)
        start=len(c.ops);shift(c,A);shift_ops=c.ops[start:]
        product_phase(c,A,Z if l==1 else Y,l,flags[0])
        c.ops.extend(reversed(shift_ops))
        erase_qrom(c,l,A)
        if l==2:c.ops.extend(reversed(square_ops))
    c.ops.extend(reversed(norm.ops))
    return c

def replay_cert(c,optimize=False):
    size=1<<W;mask=(1<<size)-1
    x=np.arange(size,dtype=np.uint32)
    q=c.summary()['qubits']
    init=[pack((x>>i)&1) for i in range(W)]+[0]*(q-W)
    wires=init.copy();pending={};rotations=[];out=[];erased=0
    for op,*v in c.ops:
        if op=='X':wires[v[0]]^=mask
        elif op=='CX':wires[v[1]]^=wires[v[0]]
        elif op=='CCX':
            a,b,t=v;prod=wires[a]&wires[b]
            if optimize and t>=W and wires[t]==prod:
                wires[t]=0;erased+=1
                out.extend([('HMR',t,0),('CZIF',a,b,0)])
                # Equivalent for both values of the fresh outcome;
                # no outstanding phase for b0.
                assert not pending.get(0,0)
                continue
            wires[t]^=prod
        elif op=='HMR':
            t,j=v
            assert not pending.get(j,0) and t>=W
            pending[j]=wires[t];wires[t]=0
        elif op=='CZIF':
            a,b,j=v;assert j in pending
            pending[j]^=wires[a]&wires[b]
        elif op=='Z_POW':
            a,angle=v
            rotations.append((angle,hashlib.sha256(wires[a].to_bytes(size//8,'little')).hexdigest()))
        else:raise ValueError(op)
        out.append((op,*v))
    assert wires==init and not any(pending.values())
    return out,rotations,erased

def save_ops(ops,path):
    with open(path,'w') as f,localcontext() as ctx:
        ctx.prec=85
        for i in range(W):f.write(f'APPEND_TO_REGISTER q{i} r0\n')
        f.write('REGISTER r0 "x"\n')
        for op,*v in ops:
            if op=='HMR':f.write(f'HMR q{v[0]} b{v[1]}\n')
            elif op=='CZIF':f.write(f'CZ q{v[0]} q{v[1]} if b{v[2]}\n')
            elif op=='Z_POW':
                angle=format(Decimal(2*v[1])/Decimal(U),'f')
                if '.' not in angle:angle+='.0'
                f.write(f'Z_POW q{v[0]} {angle}\n')
            else:f.write(op+' '+' '.join(f'q{i}' for i in v)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='split-qrom.kmx')
    p.add_argument('--receipt',default='split-qrom-receipt.json')
    args=p.parse_args()
    base=build();cert=certificate(base)
    base_ops,base_rot,base_erase=replay_cert(base,True)
    c=build_split();ops,rot,erased=replay_cert(c,True)
    assert rot==base_rot
    # Recheck the fully emitted instruction stream, including b0.
    c.ops=ops
    _,again,_=replay_cert(c,False);assert again==base_rot
    counts=Counter(o[0] for o in ops);old=Counter(o[0] for o in base_ops)
    assert counts['CCX']<old['CCX']
    assert c.summary()['qubits']==base.summary()['qubits']
    save_ops(ops,args.out)
    q=c.summary()['qubits']
    stats=dict(**cert,all_basis_inputs=1<<W,all_branches_certified=True,
        qubits=q,base_INV015_CCX=old['CCX'],new_CCX=counts['CCX'],
        removed_CCX=old['CCX']-counts['CCX'],exact_score_reduction=q*(old['CCX']-counts['CCX']),
        local_erasure_count=erased,base_local_erasure_count=base_erase,
        gate_counts=dict(counts),sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(stats,f,indent=2)
    print(json.dumps(stats),flush=True)
