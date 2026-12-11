"""INV-027: row-local interval compensation and common dyadic lattice.
Exact constraints on the mathematical domain; no verifier sampling.
"""
from joint_filtration import *
import folded_residual as fr

ROW_CAP=24
ORIGINAL={r:tuple(v) for r,v in CT.items()}
ORIGINAL_WIDTH=CW[0]
ROWS0=np.arange(64,256,dtype=np.int64)
A0=np.array([ORIGINAL[int(r)][0] for r in ROWS0],dtype=np.int64)
MAX0=(1<<(ORIGINAL_WIDTH-10))-1

def intervals_for(l,u,d1,d2,sh,starts):
    lo=np.maximum.reduceat(-np.right_shift(-(l-d1+d2),sh),starts)
    hi=np.minimum.reduceat(np.right_shift(u-d1+d2,sh),starts)
    # Restrict to the original unsigned register width.
    return np.maximum(lo,-A0),np.minimum(hi,MAX0-A0)

def choose_lattice(lo,hi):
    a=A0+lo;b=A0+hi
    if np.any(a>b):return None
    for d in range(ORIGINAL_WIDTH-10,-1,-1):
        step=1<<d
        left=((a+step-1)//step)*step;right=(b//step)*step
        if np.all(left<=right):
            q=np.clip(((A0+step//2)//step)*step,left,right)
            assert np.all(q>=a) and np.all(q<=b) and np.all(q%step==0)
            return d,q-A0
    raise AssertionError('nonempty integer intervals')

def find_rows(words):
    a,z,y,p=arithmetic_words();v,s=normalize_values()
    rows=(v[1:N+1]>>R).astype(np.int64)
    order=np.argsort(rows,kind='stable')
    sr=rows[order];ur,starts=np.unique(sr,return_index=True)
    assert np.array_equal(ur,ROWS0)
    sh=(14+s[1:N+1][order]).astype(np.int64)
    lo,hi=integer_intervals(RATIO)
    l=(lo-p[1:N+1])[order];u=(hi-p[1:N+1])[order]
    z=z[1:N+1][order];y=y[1:N+1][order]
    d1=omitted(a[1:N+1,1][order],z,CW[1],R,ROW_CAP)
    d2=omitted(a[1:N+1,2][order],y,CW[2],FM,ROW_CAP)
    del a,p,v,s,z,y
    # A subset may reject, never accept. All survivors receive full
    # exact interval checks; include at least one entry from every row.
    subset=np.unique(np.concatenate((np.arange(0,N,64),starts,
                                     np.r_[starts[1:]-1,N-1])))
    sur,sstarts=np.unique(sr[subset],return_index=True)
    assert np.array_equal(sur,ROWS0)
    sl,su,ss=l[subset],u[subset],sh[subset]
    sd1=[x[subset] for x in d1];sd2=[x[subset] for x in d2]
    result=[];screen_pass=0
    for h1 in range(ROW_CAP+1):
        for h2 in range(ROW_CAP+1):
            a,b=intervals_for(sl,su,sd1[h1],sd2[h2],ss,sstarts)
            if np.any(a>b):continue
            screen_pass+=1
            a,b=intervals_for(l,u,d1[h1],d2[h2],sh,starts)
            chosen=choose_lattice(a,b)
            if chosen is None:continue
            d,k=chosen
            removed=sum(sum(t[0]<h for t in w['terms']) for w,h in zip(words,(h1,h2)))
            removed_direct=sum(sum(t[0]<h for t in w['direct']) for w,h in zip(words,(h1,h2)))
            result.append(dict(h1=h1,h2=h2,dyadic=d,correction=k.tolist(),
                               removed_products=removed,removed_direct=removed_direct,
                               min_interval_width=int(np.min(b-a)),
                               changed_rows=int(np.count_nonzero(k))))
    assert any(r['h1']==r['h2']==0 for r in result)
    result.sort(key=lambda t:(t['removed_products']+t['removed_direct']+t['dyadic'],
                              t['dyadic'],t['removed_products']),reverse=True)
    return result,screen_pass

def build_row(words,plans,cut):
    # All coefficient lookup functions access the same mutable CT/CW
    # objects. Temporarily replace only the constant coefficient table
    # with its exact dyadic quotient, then restore both objects.
    d=cut['dyadic'];k=cut['correction']
    assert 0<=d<=SCALES[0]
    new=[(ORIGINAL[int(r)][0]+v)>>d for r,v in zip(ROWS0,k)]
    assert all((q<<d)==ORIGINAL[int(r)][0]+v for q,r,v in zip(new,ROWS0,k))
    try:
        for r,q in zip(ROWS0,new):CT[int(r)]=[q,*ORIGINAL[int(r)][1:]]
        CW[0]=max(new).bit_length()+10
        assert CW[0]>=23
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
                for i,a in enumerate(A):phase_angle(c,a,1<<i,1<<(SCALES[0]+10-d))
            else:
                word=words[l-1];Pv=Z if l==1 else Y
                sign=-1 if l==1 else 1;exp=word['exponent']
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
    finally:
        for r,v in ORIGINAL.items():CT[r]=list(v)
        CW[0]=ORIGINAL_WIDTH

def certify_row(c,cut):
    # Independent formula, with original table restored.
    assert CW[0]==ORIGINAL_WIDTH
    a,z,y,p=arithmetic_words()
    v,s=normalize_values();r=v>>R
    corr=np.zeros(256,dtype=np.int64)
    corr[64:]=cut['correction']
    p+=np.left_shift(corr[r],(14+s).astype(np.int64))
    for l,h,Pv,sgn in [(1,cut['h1'],z,1),(2,cut['h2'],y,-1)]:
        nb=R if l==1 else FM
        for i in range(CW[l]):
            for j in range(nb):
                if i+j<h:
                    p+=sgn*(((a[:,l]>>i)&(Pv>>j)&1)<<(i+j))
    lo,hi=integer_intervals(RATIO)
    assert np.all(p[1:N+1]>=lo) and np.all(p[1:N+1]<=hi)
    p=p.astype(np.uint64)<<(64-EXP)
    planes=[0]*64;exact_phase(c,planes,1)
    assert all(b==pack((p>>i)&1) for i,b in enumerate(planes))
    return True

def brief(cut):return {k:v for k,v in cut.items() if k!='correction'}

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='row-lattice.kmx')
    p.add_argument('--receipt',default='row-lattice-receipt.json')
    args=p.parse_args()
    words=support_center();feasible,screen=find_rows(words)
    margin=float((1-RATIO)/F(D*2048))*0.999
    # Include the greatest common lattice factor even if not among the
    # top product-removal candidates.
    shortlist=feasible[:4]
    lattice=max(feasible,key=lambda t:(t['dyadic'],t['removed_products']))
    if lattice not in shortlist:shortlist.append(lattice)
    choices=[]
    for cut in shortlist:
        w=cut_words(words,cut['h1'],cut['h2'])
        estimate,plans,cap=select_center(w,margin)
        raw=build_row(w,plans,cut)
        ops,_,_=replay_cert(raw,True)
        score=cost_proxy(raw,ops,margin)['score_proxy']
        choices.append((score,raw,cut))
    choices.sort(key=lambda x:x[0])
    candidates=[]
    for _,raw,cut in choices[:2]:
        c,res=optimize(raw,margin)
        candidates.append((res['selected']['score_proxy'],c,cut,'affine',res['selected']))
        d,s=ContractionCompiler(raw).run()
        ops,_=collect(d);e=Circuit();e.used=d.used.copy();e.ops=ops
        for name,candidate in [('rank_contraction',d),('rank_collected',e)]:
            row=cost_proxy(candidate,candidate.ops,margin)
            candidates.append((row['score_proxy'],candidate,cut,name,row))
    _,c,cut,mode,row=min(candidates,key=lambda x:x[0])
    assert certify_row(c,cut)
    save_ops(c.ops,args.out)
    receipt=dict(mode=mode,selected=row,cut=cut,feasible_pairs=len(feasible),screen_survivors=screen,
        total_pairs=(ROW_CAP+1)**2,shortlist=[brief(t) for t in shortlist],
        alternatives=[dict(mode=m,cut=brief(t),**r) for _,_,t,m,r in candidates],
        certified_relative_tolerance_ratio=str(RATIO),valid_inputs=N,all_basis_inputs=1<<W,
        all_branches_certified=True,exact_phase_equality_to_integer_formula=True,
        sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(receipt,f,indent=2)
    print(json.dumps(receipt),flush=True)
