"""INV-018: weighted Boolean monomial filtration of the square.
Keep high-weight monomials, add minimax lattice midpoint of omitted sum.
Exact rational bound; independent exhaustive integer square replay.
"""
from boolean_basis import *

def filtered_terms(h):
    rows=[[] for _ in range(R)];omitted=0
    for i in range(R):
        for j in range(i,R):
            e=2*i if j==i else i+j+1
            if e<h:omitted+=1<<e
            else:rows[i].append((e-h,j))
    # Nearest lattice point to half of the omitted interval.
    C=((omitted+(1<<h))//(1<<(h+1)))*(1<<h)
    return rows,omitted,C

def bound(h,rot=1252):
    rows,E,C=filtered_terms(h);rho=F(1,129)
    trunc=(1+rho)*(F(5,64)*rho**3+F(35,128)*rho**4/(1-rho))
    coeff=F(3,2**B)
    # Exact C2/f(u) <= (3 rho^2/2)(1+rho)+2^-B.
    filt=((1+rho)*F(3,2)*rho**2+F(1,2**B))*F(max(C,E-C),2**(2*R))
    emit=F(2048*rot,2**65)
    return D*(trunc+coeff+filt+emit),D*filt

H=max(h for h in range(2*R) if bound(h)[0]<F(9,10))
M=2*R-H
ROWS,E,C=filtered_terms(H)
assert H==13 and M==15
assert ((1<<R)-1)**2-E+C<1<<(2*R)

def square_filtered(c,Z,Y,temp,carry):
    assert len(Y)==len(temp)==M
    for i,q in enumerate(Y):
        if (C>>H)>>i&1:c.add('X',q)
    for i,row in enumerate(ROWS):
        if not row:continue
        lo=min(e for e,j in row)
        start=len(c.ops)
        for e,j in row:
            t=temp[e-lo]
            if j==i:c.add('CX',Z[i],t)
            else:c.add('CCX',Z[i],Z[j],t)
        prep=c.ops[start:]
        add_mod(c,temp[:M-lo],Y[lo:],carry)
        c.ops.extend(reversed(prep))

def filtered_phase(c,A,Y,flag):
    den=1<<(B+10+2*R-H)
    for i,a in enumerate(A):
        for j,y in enumerate(Y):
            num=1<<(i+j)
            if (num*U+den//2)//den%U==0:continue
            c.add('CCX',a,y,flag);phase_angle(c,flag,num,den);c.add('CCX',a,y,flag)

def build_filtered():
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
        if l==2:filtered_phase(c,A,Y,A[-1]+1)
        else:product_phase(c,A,Z,l,A[-1]+1)
        c.ops.extend(reversed(shift_ops));erase_anf(c,l,A)
        if l==2:c.ops.extend(reversed(sq))
    c.ops.extend(reversed(norm.ops))
    return c

def filtered_values(z):
    y=np.full(len(z),C>>H,dtype=np.int64)
    for i,row in enumerate(ROWS):
        for e,j in row:
            y+=(((z>>i)&1)&((z>>j)&1))<<e
    return y

def test_filtered_square():
    size=1<<R;z=np.arange(size,dtype=np.int64);mask=(1<<size)-1
    Z=list(range(R));Y=list(range(R,R+M));T=list(range(R+M,R+2*M))
    c=Circuit();square_filtered(c,Z,Y,T,R+2*M)
    initial=[pack((z>>i)&1) for i in Z]+[0]*(2*M+1)
    wires=initial.copy();replay(c.ops,wires,mask)
    y=filtered_values(z)
    assert np.all(y>=0) and np.all(y<(1<<M))
    assert np.max(np.abs((y<<H)-z*z))==max(C,E-C)
    assert wires[:R]==initial[:R] and not any(wires[R+M:])
    assert wires[R:R+M]==[pack((y>>i)&1) for i in range(M)]
    replay(reversed(c.ops),wires,mask);assert wires==initial
    return dict(square_inputs=size,square_forward_CCX=sum(o[0]=='CCX' for o in c.ops))

def classical_filtered():
    t=np.zeros((4*2**K,3),dtype=np.int64)
    for row,v in TABLE.items():t[row]=v
    y=filtered_values(np.arange(1<<R,dtype=np.int64))
    worst=0.;wx=0;count=0
    for e in range(11):
        x=np.arange(4**e,min(4**(e+1)-1,N)+1,dtype=np.int64)
        u=x<<(20-2*e);row=u>>R;z=u&((1<<R)-1);a=t[row]
        g=(a[:,0]-a[:,1]*z.astype(np.float64)/2**R+a[:,2]*y[z].astype(np.float64)/2**M)/2**(B+e)
        f=1/np.sqrt(x);ratio=np.abs(g-f)*D/f
        assert np.all(ratio<1)
        i=int(np.argmax(ratio));count+=len(x)
        if ratio[i]>worst:worst=float(ratio[i]);wx=int(x[i])
    assert count==N
    return dict(valid_inputs=count,max_ratio=worst,worst_x=wx)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='filtered.kmx')
    p.add_argument('--receipt',default='filtered-receipt.json')
    args=p.parse_args()
    base=build_basis();base_ops,base_rot,_=replay_cert(base,True)
    c=build_filtered();ops,rot,erased=replay_cert(c,True)
    c.ops=ops
    _,again,_=replay_cert(c,False);assert again==rot
    counts=Counter(o[0] for o in ops);old=Counter(o[0] for o in base_ops)
    q=c.summary()['qubits'];oldq=base.summary()['qubits']
    assert q<oldq and counts['CCX']<old['CCX'] and len(rot)<len(base_rot)
    cert,part=bound(H,len(rot));assert cert<F(9,10)
    stats=dict(**test_filtered_square(),**classical_filtered(),qubits=q,base_INV017_Q=oldq,
        old_CCX=old['CCX'],new_CCX=counts['CCX'],old_rotations_actual=len(base_rot),new_rotations_actual=len(rot),
        certified_ratio=float(cert),square_error_ratio=float(part),cutoff=H,square_bits=M,
        omitted_weight=E,midpoint=C,max_square_integer_error=max(C,E-C),
        all_basis_inputs=1<<W,all_branches_certified=True,local_erasure_count=erased,gate_counts=dict(counts))
    save_ops(ops,args.out)
    stats['sha256']=hashlib.sha256(open(args.out,'rb').read()).hexdigest()
    with open(args.receipt,'w') as f:json.dump(stats,f,indent=2)
    print(json.dumps(stats),flush=True)
