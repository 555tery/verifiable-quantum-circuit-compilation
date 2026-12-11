"""INV-029: adaptive piecewise affine phase with joint coefficient lookup.

The complete normalized mathematical interval is certified using exact
integer square roots, before circuit synthesis. No square register.
"""
from joint_coefficients import *
from collections import Counter

GN=1<<43
V0=1<<20
V1=4*V0
BLOCK=1<<12
SPECS_LINEAR=((2,5),(3,6),(3,7),(4,7))

def normalized_intervals():
    den=(RATIO.denominator*D)**2
    low=(GN*(RATIO.denominator*D-RATIO.numerator))**2*V0
    high=(GN*(RATIO.denominator*D+RATIO.numerator))**2*V0
    def lower(v):
        q=den*v;k=isqrt(low//q)
        return k+int(k*k*q<low)
    lo=np.fromiter((lower(v) for v in range(V0,V1)),dtype=np.int64,count=V1-V0)
    hi=np.fromiter((isqrt(high//(den*v)) for v in range(V0,V1)),dtype=np.int64,count=V1-V0)
    return lo,hi

def adaptive_table(lo,hi,d0,d1):
    leaves=[];unit=1<<(14+d0);step=1<<d1
    def fit(a,b):
        lower=lo[a-V0:b-V0];upper=hi[a-V0:b-V0]
        z=np.arange(a,b,dtype=np.int64)&(BLOCK-1)
        nom=int(lower[0])+int(upper[0])-int(lower[-1])-int(upper[-1])
        div=2*(b-a-1)*step;q=(nom+div//2)//div
        best=None
        for n in (q,q-1,q+1,q-2,q+2):
            if n<0:continue
            slope=n*step
            l=(int(np.max(lower+slope*z))+unit-1)//unit
            u=int(np.min(upper+slope*z))//unit
            if l>u:continue
            a0=(l+u)//2
            cand=(u-l,-abs(n-q),a0,n)
            if best is None or cand>best:best=cand
        if best is None:return False
        leaves.append((a,b,best[2],best[3]));return True
    def visit(a,b):
        if fit(a,b):return
        if b-a<=256:raise ValueError(('no restricted fit',a,b,d0,d1))
        m=(a+b)//2;visit(a,m);visit(m,b)
    for a in range(V0,V1,BLOCK):visit(a,a+BLOCK)
    assert leaves[0][0]==V0 and leaves[-1][1]==V1
    assert all(x[1]==y[0] for x,y in zip(leaves,leaves[1:]))
    v=np.arange(V0,V1,dtype=np.int64);z=v&(BLOCK-1)
    a0=np.empty(len(v),dtype=np.int64);a1=np.empty_like(a0)
    for a,b,c0,c1 in leaves:
        a0[a-V0:b-V0]=c0;a1[a-V0:b-V0]=c1
    p=(a0<<(14+d0))-(a1<<d1)*z
    assert np.all(p>=lo) and np.all(p<=hi)
    return leaves

def spec(leaves,ds):
    n0=max(a for _,_,a,b in leaves).bit_length()
    n1=max(b for _,_,a,b in leaves).bit_length()
    rmin=min((b-a).bit_length()-1 for a,b,_,_ in leaves)
    assert 8<=rmin<=12
    tab=np.zeros((1<<(W-rmin),2),dtype=np.uint64)
    trie={}
    for a,b,c0,c1 in leaves:
        k=(b-a).bit_length()-1
        assert b-a==1<<k and a%(1<<k)==0
        tab[a>>rmin:b>>rmin]=[c0,c1]
        trie[(W-k,a>>k)]=(c0,c1)
    return dict(leaves=leaves,ds=ds,n0=n0,n1=n1,rmin=rmin,table=tab,trie=trie)

def tree_walk(c,controls,flags,leaves,leaf):
    # Complementary siblings: one nonlinear prefix bit per internal node.
    live=set(leaves)
    for d,p in leaves:
        for i in range(d):live.add((i,p>>(d-i)))
    def visit(d,p):
        if (d,p) in leaves:
            leaf(leaves[(d,p)],flags[d-1]);return
        assert (d,p) in live and d<len(controls)
        q=controls[d];t=flags[d]
        op=('CX',q,t) if d==0 else ('CCX',flags[d-1],q,t)
        toggle=('X',t) if d==0 else ('CX',flags[d-1],t)
        c.add(*op)
        if (d+1,2*p+1) in live:visit(d+1,2*p+1)
        if (d+1,2*p) in live:
            c.add(*toggle);visit(d+1,2*p);c.add(*toggle)
        c.add(*op)
    visit(0,0)

def load_joint(c,sp,A,B,flags):
    def leaf(pair,t):
        for v,reg in zip(pair,(A,B)):
            for j in range(len(reg)):
                if v>>j&1:c.add('CX',t,reg[j])
    tree_walk(c,list(range(W-1,sp['rmin']-1,-1)),flags,sp['trie'],leaf)

def erase_joint(c,sp):
    # All words already measured. The pending phases from the two
    # coefficient blocks are corrected together by a split address.
    r=sp['rmin'];n0=sp['n0'];n1=sp['n1']
    low_n=4;hi_n=W-r-low_n
    work=iter(range(BASE,BASE+64))
    start=len(c.ops)
    low=monomials(c,list(range(r,r+low_n)),work,True)
    prep=c.ops[start:]
    flags=[next(work) for _ in range(hi_n)]
    tab=sp['table']
    leaves={(hi_n,h):h for h in range(1<<(hi_n-2),1<<hi_n)}
    def leaf(h,H):
        vals=[int(a)|(int(b)<<n0) for a,b in tab[h<<low_n:(h+1)<<low_n]]
        for k in range(low_n):
            for m in range(1<<low_n):
                if m>>k&1:vals[m]^=vals[m^(1<<k)]
        for m,v in enumerate(vals):
            while v:
                b=v&-v;v^=b;j=b.bit_length()-1
                c.ops.append(('CZIF',H,low[m],j+1))
    tree_walk(c,list(range(W-1,r+low_n-1,-1)),flags,leaves,leaf)
    c.ops.extend(reversed(prep))

def support_linear(sp):
    v,s=normalize_values();r=sp['rmin'];d0,d1=sp['ds']
    z=v&(BLOCK-1);a=sp['table'][v>>r,1]<<s.astype(np.uint64)
    ab=[pack((a>>i)&1) for i in range(sp['n1']+10)]
    zb=[pack((z>>j)&1) for j in range(12)]
    exp=EXP-d1;terms=[];direct=[];zero=0
    for i,b in enumerate(ab):
        for j,q in enumerate(zb):
            w=i+j
            if w>=exp:continue
            p=b&q
            if not p:zero+=1;continue
            if p==b:direct.append((w,0,i));continue
            if p==q:direct.append((w,1,j));continue
            terms.append((w,i,j))
    return dict(terms=sorted(terms),direct=direct,exponent=exp,zero=zero)

def build_linear(sp,word,plan=None,reference=False):
    c=Circuit();norm=Normalizer(0).build()
    for op in norm.ops:c.add(*op)
    n0,n1=sp['n0'],sp['n1'];d0,d1=sp['ds']
    A=list(range(BASE,BASE+n0+10))
    B=list(range(A[-1]+1,A[-1]+1+n1))
    flags=A[n0:]+list(range(B[-1]+1,B[-1]+1+max(0,W-sp['rmin']-10)))
    assert len(flags)>=W-sp['rmin']
    load_joint(c,sp,A[:n0],B,flags)
    start=len(c.ops);shift(c,A);shift_ops=c.ops[start:]
    for i,a in enumerate(A):phase_angle(c,a,1<<i,1<<(39-d0))
    c.ops.extend(reversed(shift_ops))
    for j,a in enumerate(A[:n0]):c.ops.append(('HMR',a,j+1))
    # Move the slope into the now clean constant register. Keep its
    # measured outcomes until the shared correction at the end.
    assert n1+10<=len(A)
    C=A[:n1+10]
    for a,b in zip(C,B):
        c.add('CX',b,a);c.add('CX',a,b)
    start=len(c.ops);shift(c,C);shift_ops=c.ops[start:]
    Z=list(range(12));first=C[-1]+1;exp=word['exponent']
    if reference:
        for i,a in enumerate(C):
            for j,z in enumerate(Z):
                if i+j<exp:
                    c.add('CCX',a,z,first);phase_angle(c,first,-(1<<(i+j)),1<<exp)
                    c.add('CCX',a,z,first)
    elif plan is not None:
        for w,kind,i in word['direct']:
            phase_angle(c,(C if kind==0 else Z)[i],-(1<<w),1<<exp)
        start=0
        for end in plan:
            weighted_batch(c,C,Z,word['terms'][start:end],first,exp,-1);start=end
        assert start==len(word['terms'])
    c.ops.extend(reversed(shift_ops))
    for j,a in enumerate(C[:n1]):c.ops.append(('HMR',a,n0+j+1))
    erase_joint(c,sp)
    c.ops.extend(reversed(norm.ops))
    return c

def select_linear(sp,word,margin):
    core=build_linear(sp,word);ops,_,_=replay_cert(core,True);core.ops=ops
    fixed=cost_proxy(core,ops,margin)
    first=BASE+sp['n1']+10
    options=segment_options(word['terms'],word['exponent'],90-first)
    best=None
    for Q in range(max(fixed['Q'],first+1),91):
        for gamma in (6.5,7.5,8.5,9.5):
            out=partition(options,Q-first,gamma)
            if out is None:continue
            plan,(ccx,r,t)=out
            dr,dt=classes([a[0] for a in word['direct']],word['exponent'])
            ccx+=fixed['CCX'];r+=dr+fixed['R'];t+=dt+fixed['T']
            price=(.56*log2(r/(pi*margin))+5.3)/4
            score=Q*(ccx+t/4+r*price)
            if best is None or score<best[0]:best=(score,plan,Q)
    assert best is not None
    return best

def certify_linear(c,sp):
    v,s=normalize_values();d0,d1=sp['ds']
    A=sp['table'][v>>sp['rmin'],0].astype(np.int64)
    B=sp['table'][v>>sp['rmin'],1].astype(np.int64)
    p=np.left_shift((A<<(14+d0))-(B<<d1)*(v&(BLOCK-1)),s.astype(np.int64))
    lo,hi=integer_intervals(RATIO)
    assert np.all(p[1:N+1]>=lo) and np.all(p[1:N+1]<=hi)
    p=p.astype(np.uint64)<<(64-EXP)
    planes=[0]*64;exact_phase(c,planes,1)
    assert all(b==pack((p>>i)&1) for i,b in enumerate(planes))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='adaptive-linear.kmx')
    p.add_argument('--receipt',default='adaptive-linear-receipt.json')
    args=p.parse_args()
    lo,hi=normalized_intervals()
    margin=float((1-RATIO)/F(D*2048))*0.999
    choices=[]
    for ds in SPECS_LINEAR:
        leaves=adaptive_table(lo,hi,*ds);sp=spec(leaves,ds)
        word=support_linear(sp);est,plan,cap=select_linear(sp,word,margin)
        raw=build_linear(sp,word,plan);ops,_,_=replay_cert(raw,True)
        row=cost_proxy(raw,ops,margin)
        print(json.dumps(dict(ds=ds,segments=len(leaves),widths=[sp['n0'],sp['n1']],predicted=row)),flush=True)
        choices.append((row['score_proxy'],raw,sp,word))
    choices.sort(key=lambda t:t[0])
    candidates=[]
    for _,raw,sp,word in choices[:2]:
        c,res=optimize(raw,margin)
        candidates.append((res['selected']['score_proxy'],c,sp,'affine',res['selected']))
        d,s=ContractionCompiler(raw).run()
        ops,_=collect(d);e=Circuit();e.used=d.used.copy();e.ops=ops
        for name,candidate in [('rank_contraction',d),('rank_collected',e)]:
            row=cost_proxy(candidate,candidate.ops,margin)
            candidates.append((row['score_proxy'],candidate,sp,name,row))
    _,c,sp,mode,row=min(candidates,key=lambda x:x[0])
    certify_linear(c,sp)
    save_ops(c.ops,args.out)
    receipt=dict(mode=mode,selected=row,ds=sp['ds'],segments=len(sp['leaves']),
        widths=[sp['n0'],sp['n1']],segment_lengths=dict(Counter(b-a for a,b,_,_ in sp['leaves'])),
        normalized_domain=V1-V0,valid_inputs=N,all_basis_inputs=1<<W,
        certified_relative_tolerance_ratio=str(RATIO),no_square_register=True,
        all_branches_certified=True,exact_phase_equality_to_integer_formula=True,
        alternatives=[dict(mode=m,ds=s['ds'],segments=len(s['leaves']),**r) for _,_,s,m,r in candidates],
        sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(receipt,f,indent=2)
    print(json.dumps(receipt),flush=True)
