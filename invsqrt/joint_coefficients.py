"""INV-028: joint coefficient lattice synthesis with exact local feasibility."""
from row_lattice import *
from contextlib import contextmanager

OLD_WIDTHS=tuple(CW)
SPECS=[
    ((0,0,0),13,14),((1,2,3),13,14),((2,3,4),13,14),
    ((2,4,4),14,15),((3,4,5),13,14),((2,3,3),15,15),
    ((1,2,2),15,16),((0,0,0),16,16),((1,3,4),0,0),
    ((0,0,0),0,0),
]

def domain():
    v,s=normalize_values()
    r=v>>R;z=(v&(L-1)).astype(np.int64);y=fs(fv(z))
    lo,hi=integer_intervals(RATIO)
    # Normalize exact interval endpoints by the power-of-four scale.
    ss=s[1:N+1].astype(np.int64)
    lo=-np.right_shift(-lo,ss);hi=np.right_shift(hi,ss)
    order=np.argsort(r[1:N+1],kind='stable')
    rr=r[1:N+1][order];ur,starts=np.unique(rr,return_index=True)
    assert np.array_equal(ur,ROWS0)
    ends=np.r_[starts[1:],N]
    # Sort each vector once; slices share these five backing arrays.
    columns=(z[1:N+1][order],y[1:N+1][order],ss[order],lo[order],hi[order])
    return {int(i):tuple(col[a:b] for col in columns)
            for i,a,b in zip(ur,starts,ends)}

def product_keep(c,z,s,h):
    # 2^-s times the filtered product of (2^s*c) and z.
    # All operations are exact integers, even with variable s.
    if not h:return c*z
    out=np.zeros_like(z)
    i=0
    while c:
        if c&1:
            cut=np.maximum(h-s-i,0)
            out+=np.left_shift(np.left_shift(np.right_shift(z,cut),cut),i)
        i+=1;c>>=1
    return out

def nearby(c,d):
    step=1<<d;q=(c+step//2)//step
    # Finite, explicitly restricted lattice search. Nonnegative slope.
    return sorted({max(0,(q+i)*step) for i in (0,-1,1,-2,2)},
                  key=lambda a:(abs(a-c),a))

def fit(r,data,ds,h1,h2):
    z,y,s,lo,hi=data;a0,a1,a2=ORIGINAL[r]
    # screen only rejects candidates; all accepted tables pass full checks.
    sub=np.unique(np.r_[0,np.arange(0,len(z),64),len(z)-1])
    c1s=nearby(a1,ds[1]);c2s=nearby(a2,ds[2])
    step=1<<ds[0];unit=1<<14
    max0=(1<<(OLD_WIDTHS[0]-10))-1
    max1=(1<<(OLD_WIDTHS[1]-10))-1
    max2=(1<<(OLD_WIDTHS[2]-10))-1
    c1s=[c for c in c1s if c<=max1];c2s=[c for c in c2s if c<=max2]
    p1={c:product_keep(c,z[sub],s[sub],h1) for c in c1s}
    p2={c:product_keep(c,y[sub],s[sub],h2) for c in c2s}
    full1={};full2={}
    def interval(a,b):
        lower=max(0,int(np.max(-np.floor_divide(-(lo[sub]+a-b),unit*step))))
        upper=min(max0//step,int(np.min(np.floor_divide(hi[sub]+a-b,unit*step))))
        return lower,upper
    best=None
    for b in c1s:
        for c in c2s:
            low,high=interval(p1[b],p2[c])
            if low>high:continue
            if b not in full1:full1[b]=product_keep(b,z,s,h1)
            if c not in full2:full2[c]=product_keep(c,y,s,h2)
            v=full1[b]-full2[c]
            low=max(low,int(np.max(-np.floor_divide(-(lo+v),unit*step))))
            high=min(high,int(np.min(np.floor_divide(hi+v,unit*step))))
            if low>high:continue
            a=min(high,max(low,(a0+step//2)//step))*step
            # Prefer coefficients near the analytic model and with fewer
            # nonzero bits; not an optimal circuit synthesis claim.
            cost=(abs(a-a0)+abs(b-a1)+abs(c-a2),a.bit_count()+b.bit_count()+c.bit_count())
            if best is None or cost<best[0]:best=(cost,[a,b,c])
    return None if best is None else best[1]

def linear_obstruction(data):
    # Three exact intervals at equally spaced residuals, s=0 or s=1.
    # For any affine line, P(z0)+P(z2)=2P(z1). A positive lower bound
    # on the convexity gap excludes ALL affine approximants for that row.
    witnesses={}
    for r,(z,y,s,lo,hi) in data.items():
        for ss in sorted(set(s.tolist())):
            ii=np.flatnonzero(s==ss)
            if len(ii)<3:continue
            zz=z[ii];order=np.argsort(zz);ii=ii[order];zz=zz[order]
            a=int(zz[0]);c=int(zz[-1])
            if (a+c)%2:c-=1
            b=(a+c)//2
            j=np.searchsorted(zz,[a,b,c])
            if np.any(j>=len(zz)) or not np.array_equal(zz[j],[a,b,c]):continue
            i0,i1,i2=ii[j]
            gap=int(lo[i0])+int(lo[i2])-2*int(hi[i1])
            if gap>0:
                witnesses[r]=dict(s=int(ss),z=[a,b,c],gap=gap);break
    return witnesses

@contextmanager
def table_context(table,ds):
    try:
        for r,v in table.items():CT[r]=[a>>d for a,d in zip(v,ds)]
        CW[:]=[max(v[l] for v in CT.values()).bit_length()+10 for l in range(3)]
        yield
    finally:
        for r,v in ORIGINAL.items():CT[r]=list(v)
        CW[:]=OLD_WIDTHS

def words_for(table,ds,h1,h2):
    v,s=normalize_values();r=v>>R;z=(v&(L-1)).astype(np.int64);y=fs(fv(z))
    tab=np.zeros((256,3),dtype=np.int64)
    for k,a in table.items():tab[k]=[b>>d for b,d in zip(a,ds)]
    a=tab[r]<<s[:,None].astype(np.int64)
    words=[]
    with table_context(table,ds):
        for l,pv,h in [(1,z,h1),(2,y,h2)]:
            nb=R if l==1 else FM;exponent=EXP-ds[l]
            ab=[pack((a[:,l]>>i)&1) for i in range(CW[l])]
            pb=[pack((pv>>j)&1) for j in range(nb)]
            terms=[];direct=[];zero=0;folded=0
            for i,b in enumerate(ab):
                for j,q in enumerate(pb):
                    w=i+j
                    if w+ds[l]<h or w>=exponent:continue
                    p=b&q
                    if not p:zero+=1;continue
                    if p==b:direct.append((w,0,i));folded+=1;continue
                    if p==q:direct.append((w,1,j));folded+=1;continue
                    terms.append((w,i,j))
            words.append(dict(l=l,terms=sorted(terms),direct=direct,
                              zero=zero,fold=folded,exponent=exponent))
    return words

def build_lattice(words,ds,plans=None):
    c=Circuit();norm=Normalizer(0).build()
    for op in norm.ops:c.add(*op)
    Z=list(range(R));Y=list(range(BASE,BASE+FM))
    temp=list(range(BASE+FM,BASE+2*FM));carry=BASE+2*FM
    for l in range(3):
        if l==2:
            start=len(c.ops);fold(c,Z);folded_square(c,Z[:-1],Y,temp,carry);sq=c.ops[start:]
        first=BASE if l<2 else BASE+FM
        A=list(range(first,first+CW[l]));qrom_center(c,l,A)
        start=len(c.ops);shift(c,A);shift_ops=c.ops[start:]
        if l==0:
            for i,a in enumerate(A):phase_angle(c,a,1<<i,1<<(SCALES[0]+10-ds[0]))
        elif plans is not None:
            word=words[l-1];Pv=Z if l==1 else Y
            sign=-1 if l==1 else 1;exp=word['exponent']
            for w,kind,i in word['direct']:
                phase_angle(c,(A if kind==0 else Pv)[i],sign*(1<<w),1<<exp)
            start=0
            for end in plans[l-1]:
                weighted_batch(c,A,Pv,word['terms'][start:end],A[-1]+1,exp,sign)
                start=end
            assert start==len(word['terms'])
        c.ops.extend(reversed(shift_ops))
        # The erased coefficient register can be narrower than the 23
        # clean bits required by the existing split-ANF correction.
        padded=list(range(first,first+max(23,len(A))))
        c.used.update(padded);erase_center(c,l,padded)
        if l==2:c.ops.extend(reversed(sq))
    c.ops.extend(reversed(norm.ops))
    return c

def select_lattice(words,ds,margin):
    core=build_lattice(words,ds);ops,_,_=replay_cert(core,True);core.ops=ops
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

def certify_table(c,table,h1,h2):
    v,s=normalize_values();r=v>>R;z=(v&(L-1)).astype(np.int64);y=fs(fv(z))
    tab=np.zeros((256,3),dtype=np.int64)
    for k,a in table.items():tab[k]=a
    A=tab[r]<<s[:,None].astype(np.int64)
    p=A[:,0]<<14
    # Independent formula: enumerate retained physical products directly,
    # not the normalized fitting formula or the compiler's support list.
    for l,pv,h,sgn in [(1,z,h1,-1),(2,y,h2,1)]:
        nb=R if l==1 else FM
        for i in range(OLD_WIDTHS[l]):
            for j in range(nb):
                if i+j>=h:
                    p+=sgn*(((A[:,l]>>i)&(pv>>j)&1)<<(i+j))
    lo,hi=integer_intervals(RATIO)
    assert np.all(p[1:N+1]>=lo) and np.all(p[1:N+1]<=hi)
    p=p.astype(np.uint64)<<(64-EXP)
    planes=[0]*64;exact_phase(c,planes,1)
    assert all(b==pack((p>>i)&1) for i,b in enumerate(planes))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='joint-coefficients.kmx')
    p.add_argument('--receipt',default='joint-coefficients-receipt.json')
    args=p.parse_args()
    data=domain()
    witnesses=linear_obstruction(data)
    print(json.dumps(dict(linear_obstructed_rows=len(witnesses))),flush=True)
    margin=float((1-RATIO)/F(D*2048))*0.999
    feasible=[];search_log=[]
    for ds,h1,h2 in SPECS:
        table={}
        for r,dat in data.items():
            a=fit(r,dat,ds,h1,h2)
            if a is None:break
            table[r]=a
        search_log.append(dict(ds=ds,h1=h1,h2=h2,rows_fit=len(table)))
        if len(table)!=len(data):continue
        words=words_for(table,ds,h1,h2)
        with table_context(table,ds):
            estimate,plans,cap=select_lattice(words,ds,margin)
            widths=list(CW);raw=build_lattice(words,ds,plans)
        ops,_,_=replay_cert(raw,True)
        row=cost_proxy(raw,ops,margin)
        feasible.append((row['score_proxy'],raw,table,ds,h1,h2,widths))
        print(json.dumps(dict(ds=ds,h1=h1,h2=h2,widths=widths,proxy=row)),flush=True)
    assert feasible
    feasible.sort(key=lambda t:t[0])
    candidates=[]
    for _,raw,table,ds,h1,h2,widths in feasible[:2]:
        c,res=optimize(raw,margin)
        candidates.append((res['selected']['score_proxy'],c,table,ds,h1,h2,widths,'affine',res['selected']))
        d,s=ContractionCompiler(raw).run()
        ops,_=collect(d);e=Circuit();e.used=d.used.copy();e.ops=ops
        for name,candidate in [('rank_contraction',d),('rank_collected',e)]:
            row=cost_proxy(candidate,candidate.ops,margin)
            candidates.append((row['score_proxy'],candidate,table,ds,h1,h2,widths,name,row))
    _,c,table,ds,h1,h2,widths,mode,row=min(candidates,key=lambda x:x[0])
    certify_table(c,table,h1,h2)
    save_ops(c.ops,args.out)
    receipt=dict(mode=mode,selected=row,ds=ds,cutoffs=[h1,h2],widths=widths,
        coefficients=table,linear_obstructed_rows=len(witnesses),linear_witnesses=witnesses,
        search=search_log,feasible_architectures=len(feasible),
        certified_relative_tolerance_ratio=str(RATIO),valid_inputs=N,all_basis_inputs=1<<W,
        all_branches_certified=True,exact_phase_equality_to_integer_formula=True,
        sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(receipt,f,indent=2)
    print(json.dumps(receipt),flush=True)
