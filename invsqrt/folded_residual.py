"""INV-021: affine residual folding and heterogeneous coefficient precision.
Exact centered identity, filtered half-width square, weighted compression.
"""
from weighted_compression import *

L=1<<R
P=R-1
SCALES=(29,29,28)

def centered_coeff(row):
    center=F(2*row+1,2**(K+1));rho=F(1,2*row+1)
    c0=1+rho/2+3*rho*rho/8+15*rho**3/64
    c1=rho+3*rho*rho/2+15*rho**3/32
    c2=3*rho*rho/2
    vals=(c0-c2*F(L-2,4*L),c1-c2*F(L-1,L),c2)
    out=[]
    for a,b in zip(vals,SCALES):
        a*=2**b
        num=a.numerator**2*center.denominator
        den=a.denominator**2*center.numerator
        q=isqrt(num//den);q+=4*num>=den*(2*q+1)**2
        out.append(q)
    return out

CT={i:centered_coeff(i) for i in range(2**K,4*2**K)}
CW=[max(v[l] for v in CT.values()).bit_length()+10 for l in range(3)]

def folded_terms(h):
    rows=[[] for _ in range(P)];E=0
    for i in range(P):
        for e,j in [(i,i),(2*i,i)]+[(i+j+1,j) for j in range(i+1,P)]:
            if e<h:E+=1<<e
            else:rows[i].append((e-h,j))
    C=((E+(1<<h))//(1<<(h+1)))*(1<<h)
    return rows,E,C

def centered_bound(h,rot=1252):
    rows,E,C=folded_terms(h);rho=F(1,129)
    trunc=(1+rho)*(F(5,64)*rho**3+F(35,128)*rho**4/(1-rho))
    coeff=sum((F(1,2**b)*(F(1,4) if l==2 else 1) for l,b in enumerate(SCALES)),F(0))
    filt=((1+rho)*F(3,2)*rho**2+F(1,2**SCALES[2]))*F(max(C,E-C),L*L)
    emit=F(2048*rot,2**65)
    return D*(trunc+coeff+filt+emit),D*coeff,D*filt

FH=max(h for h in range(2*P) if centered_bound(h)[0]<F(9,10))
FM=2*P-FH
FR,FE,FC=folded_terms(FH)
assert FH==13 and FM==13 and min(CW)>=23
assert FC<=FE and ((1<<P)-1)*(1<<P)-FE+FC<1<<(2*P)

def fold(c,Z):
    c.add('X',Z[-1])
    for q in Z[:-1]:c.add('CX',Z[-1],q)
    c.add('X',Z[-1])

def folded_square(c,V,Y,temp,carry):
    assert len(V)==P and len(Y)==len(temp)==FM
    for i,q in enumerate(Y):
        if (FC>>FH)>>i&1:c.add('X',q)
    for i,row in enumerate(FR):
        if not row:continue
        lo=min(e for e,j in row)
        assert len({e for e,j in row})==len(row)
        start=len(c.ops)
        for e,j in row:
            t=temp[e-lo]
            if j==i:c.add('CX',V[i],t)
            else:c.add('CCX',V[i],V[j],t)
        prep=c.ops[start:]
        add_mod(c,temp[:FM-lo],Y[lo:],carry)
        c.ops.extend(reversed(prep))

def qrom_center(c,l,A):
    n=CW[l]-10;flags=A[n:n+W-R]
    controls=list(range(W-1,R-1,-1))
    assert len(flags)==len(controls)
    def valid(p,d):
        return (p+1)*2**(len(controls)-d)>2**K
    def visit(d,p):
        if d==len(controls):
            val=CT[p][l]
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

def erase_center(c,l,A):
    for j,q in enumerate(A):c.ops.append(('HMR',q,j+1))
    start=len(c.ops);work=iter(A)
    low=monomials(c,list(range(R,R+4)),work,True)
    high=monomials(c,list(range(R+4,W)),work)
    prep=c.ops[start:]
    vals=[CT.get(i,[0,0,0])[l] for i in range(256)]
    for bit in range(8):
        for i in range(256):
            if i>>bit&1:vals[i]^=vals[i^(1<<bit)]
    assert not any(vals[:16])
    for m,v in enumerate(vals):
        if not v:continue
        for j in range(v.bit_length()):
            if v>>j&1:c.ops.append(('CZIF',low[m&15],high[m>>4],j+1))
    c.ops.extend(reversed(prep))

def fv(z):
    v=np.where(z>=L//2,z-L//2,L//2-1-z)
    return v

def fs(v):
    y=np.full(len(v),FC>>FH,dtype=np.int64)
    for i,row in enumerate(FR):
        for e,j in row:
            y+=(((v>>i)&1)&((v>>j)&1))<<e
    return y

def support_center():
    v,s=normalize_values()
    rows=v>>R;z=(v&(L-1)).astype(np.int64)
    y=fs(fv(z))
    tab=np.zeros((256,3),dtype=np.uint64)
    for row,vals in CT.items():tab[row]=vals
    words=[]
    for l,Pv in [(1,z),(2,y)]:
        A=tab[rows,l]<<s.astype(np.uint64)
        ab=[pack((A>>i)&1) for i in range(CW[l])]
        nb=R if l==1 else FM
        pb=[pack((Pv>>j)&1) for j in range(nb)]
        exponent=SCALES[l]+10+(R if l==1 else 2*R-FH)
        terms=[];direct=[];zero=0;folded=0
        for i,a in enumerate(ab):
            for j,b in enumerate(pb):
                w=i+j
                if w>=exponent:continue
                p=a&b
                if not p:zero+=1;continue
                if p==a:direct.append((w,0,i));folded+=1;continue
                if p==b:direct.append((w,1,j));folded+=1;continue
                terms.append((w,i,j))
        words.append(dict(l=l,terms=sorted(terms),direct=direct,zero=zero,fold=folded,exponent=exponent))
    return words

def build_center(words,plans=None,reference=False):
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
            if reference:
                for i,a in enumerate(A):
                    for j,p in enumerate(Pv):
                        if i+j<exp:
                            flag=A[-1]+1
                            c.add('CCX',a,p,flag);phase_angle(c,flag,sign*(1<<(i+j)),1<<exp);c.add('CCX',a,p,flag)
            elif plans is not None:
                for w,kind,i in word['direct']:
                    phase_angle(c,(A if kind==0 else Pv)[i],sign*(1<<w),1<<exp)
                start=0
                for end in plans[l-1]:
                    weighted_batch(c,A,Pv,word['terms'][start:end],A[-1]+1,exp,sign)
                    start=end
                assert start==len(word['terms'])
        c.ops.extend(reversed(shift_ops));erase_center(c,l,A)
        if l==2:c.ops.extend(reversed(sq))
    c.ops.extend(reversed(norm.ops))
    return c

def select_center(words,margin):
    core=build_center(words);ops,_,_=replay_cert(core,True);core.ops=ops
    fixed=cost_proxy(core,ops,margin)
    first=[BASE+CW[1],BASE+FM+CW[2]]
    options=[segment_options(w['terms'],w['exponent'],90-f) for w,f in zip(words,first)]
    best=None
    for Q in range(max(fixed['Q'],max(first)+1),91):
        for gamma in (6.5,7.5,8.5,9.5):
            out=[partition(o,Q-f,gamma) for o,f in zip(options,first)]
            if any(v is None for v in out):continue
            ccx=fixed['CCX'];r=fixed['R'];t=fixed['T']
            for w,(_,v) in zip(words,out):
                ccx+=v[0];r+=v[1];t+=v[2]
                dr,dt=classes([a[0] for a in w['direct']],w['exponent'])
                r+=dr;t+=dt
            price=(.56*log2(r/(pi*margin))+5.3)/4
            score=Q*(ccx+t/4+r*price)
            if best is None or score<best[0]:best=(score,[v[0] for v in out],Q)
    assert best is not None
    return best

def test_folded():
    size=1<<R;z=np.arange(size,dtype=np.int64);mask=(1<<size)-1
    v=fv(z);y=fs(v)
    assert np.all(z*z==(L-1)*z-L*(L-2)//4+v*(v+1))
    assert np.max(np.abs((y<<FH)-v*(v+1)))==max(FC,FE-FC)
    assert np.all(y>=0) and np.all(y<(1<<FM))
    Z=list(range(R));Y=list(range(R,R+FM));T=list(range(R+FM,R+2*FM))
    c=Circuit();fold(c,Z);folded_square(c,Z[:-1],Y,T,R+2*FM)
    init=[pack((z>>i)&1) for i in Z]+[0]*(2*FM+1)
    wires=init.copy();replay(c.ops,wires,mask)
    assert wires[:P]==[pack((v>>i)&1) for i in range(P)]
    assert wires[P]==init[P] and not any(wires[R+FM:])
    assert wires[R:R+FM]==[pack((y>>i)&1) for i in range(FM)]
    replay(reversed(c.ops),wires,mask);assert wires==init
    return dict(square_inputs=size,square_forward_CCX=sum(o[0]=='CCX' for o in c.ops))

def classical_center():
    tab=np.zeros((256,3),dtype=np.int64)
    for row,v in CT.items():tab[row]=v
    y=fs(fv(np.arange(L,dtype=np.int64)))
    worst=0.;wx=0;count=0
    for e in range(11):
        x=np.arange(4**e,min(4**(e+1)-1,N)+1,dtype=np.int64)
        u=x<<(20-2*e);row=u>>R;z=u&(L-1);a=tab[row]
        g=(a[:,0]/2**SCALES[0]-a[:,1]*z.astype(np.float64)/2**(SCALES[1]+R)+a[:,2]*y[z].astype(np.float64)/2**(SCALES[2]+2*R-FH))/2**e
        target=1/np.sqrt(x);ratio=np.abs(g-target)*D/target
        assert np.all(ratio<1)
        i=int(np.argmax(ratio));count+=len(x)
        if ratio[i]>worst:worst=float(ratio[i]);wx=int(x[i])
    assert count==N
    return dict(valid_inputs=count,max_ratio=worst,worst_x=wx)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='centered-fold.kmx')
    p.add_argument('--receipt',default='centered-fold-receipt.json')
    args=p.parse_args()
    checks=dict(**test_folded(),**classical_center())
    cert,cr,sr=centered_bound(FH);margin=float((1-cert)/F(D*2048))
    words=support_center();estimate,plans,cap=select_center(words,margin)
    c=build_center(words,plans);ops,rot,_=replay_cert(c,True);c.ops=ops
    assert len(rot)<=1252 and centered_bound(FH,len(rot))[0]<F(9,10)
    reference=build_center(words,reference=True)
    refops,_,_=replay_cert(reference,True);reference.ops=refops
    planes=[0]*64
    exact_phase(reference,planes,1);exact_phase(c,planes,-1)
    assert not any(planes)
    row=cost_proxy(c,ops,margin);old=cost_proxy(reference,refops,margin)
    assert row['score_proxy']<old['score_proxy']
    save_ops(ops,args.out)
    stats=dict(**checks,selected=row,uncompressed_reference=old,estimated_score=estimate,Q_cap=cap,
        certified_ratio=float(cert),coefficient_error_ratio=float(cr),square_error_ratio=float(sr),
        scales=SCALES,coefficient_widths=CW,cutoff=FH,square_bits=FM,omitted_weight=FE,midpoint=FC,
        support=[dict(l=w['l'],zero=w['zero'],fold=w['fold'],remaining=len(w['terms'])) for w in words],
        all_basis_inputs=1<<W,all_branches_certified=True,exact_phase_equality_to_centered_reference=True,
        sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(stats,f,indent=2)
    print(json.dumps(stats),flush=True)
