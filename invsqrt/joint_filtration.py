"""INV-026: signed joint dyadic filtration with exact interval certificate.
All cuts are derived from complete mathematical domains, not verifier samples.
"""
from rank_contraction import *

EXP=SCALES[1]+10+R
assert EXP==SCALES[2]+10+2*R-FH and EXP<=64
GRID=1<<EXP
CAP=18
RATIO=F(9,10)

def arithmetic_words():
    v,s=normalize_values()
    rows=v>>R;z=(v&(L-1)).astype(np.int64)
    y=fs(fv(z))
    table=np.zeros((256,3),dtype=np.int64)
    for i,vals in CT.items():table[i]=vals
    a=table[rows]<<s[:,None].astype(np.int64)
    p=(a[:,0]<<(EXP-SCALES[0]-10))-a[:,1]*z+a[:,2]*y
    return a,z,y,p

def integer_intervals(ratio):
    # For every positive integer x in the original problem domain:
    # ceil(GRID*(1-ratio/D)/sqrt(x)) <= P <= floor(...).
    den=(ratio.denominator*D)**2
    low=(GRID*(ratio.denominator*D-ratio.numerator))**2
    high=(GRID*(ratio.denominator*D+ratio.numerator))**2
    def lower(x):
        d=den*x;k=isqrt(low//d)
        return k+int(k*k*d<low)
    lo=np.fromiter((lower(x) for x in range(1,N+1)),dtype=np.int64,count=N)
    hi=np.fromiter((isqrt(high//(den*x)) for x in range(1,N+1)),dtype=np.int64,count=N)
    return lo,hi

def omitted(a,z,na,nz,cap):
    out=[np.zeros(len(a),dtype=np.int64)]
    for w in range(cap):
        v=out[-1].copy()
        for i in range(max(0,w-nz+1),min(na,w+1)):
            j=w-i
            v+=(((a>>i)&(z>>j)&1)<<w)
        out.append(v)
    return out

def cut_words(words,h1,h2):
    out=[]
    for word,h in zip(words,(h1,h2)):
        out.append(dict(word,terms=[t for t in word['terms'] if t[0]>=h],
                             direct=[t for t in word['direct'] if t[0]>=h]))
    return out

def feasible_cuts(words):
    a,z,y,p=arithmetic_words()
    lo,hi=integer_intervals(RATIO)
    lo-=p[1:N+1];hi-=p[1:N+1]
    d1=omitted(a[:,1],z,CW[1],R,CAP)
    d2=omitted(a[:,2],y,CW[2],FM,CAP)
    feasible=[]
    # Joint signed filtration: removing the negative term increases P;
    # removing the positive term decreases P.
    for h1 in range(CAP+1):
        l=lo-d1[h1][1:N+1];u=hi-d1[h1][1:N+1]
        for h2 in range(CAP+1):
            lower=int(np.max(l+d2[h2][1:N+1]))
            upper=int(np.min(u+d2[h2][1:N+1]))
            if lower>upper:continue
            k=0 if lower<=0<=upper else (lower+upper)//2
            removed=sum(sum(t[0]<h for t in w['terms']) for w,h in zip(words,(h1,h2)))
            removed_direct=sum(sum(t[0]<h for t in w['direct']) for w,h in zip(words,(h1,h2)))
            feasible.append(dict(h1=h1,h2=h2,k=k,interval=[lower,upper],
                                 removed_products=removed,removed_direct=removed_direct))
    assert any(r['h1']==r['h2']==0 for r in feasible)
    # Favor fewer product predicates, while accounting for direct phases
    # and the one possible constant rotation. This is a shortlist heuristic.
    feasible.sort(key=lambda t:(t['removed_products']+t['removed_direct']-bool(t['k']),
                                 t['removed_products'],t['h1']+t['h2']),reverse=True)
    return feasible

def corrected(c,k):
    if k:
        # q_W is initially clean before normalization.
        d=Circuit();d.add('X',W);phase_angle(d,W,k,GRID);d.add('X',W)
        c.ops=d.ops+c.ops;c.used.update(d.used)
    return c

def expected(row):
    a,z,y,p=arithmetic_words()
    # Independent formula: do not use the filtered compiler product list.
    for l,h,Pv,sgn in [(1,row['h1'],z,1),(2,row['h2'],y,-1)]:
        nb=R if l==1 else FM
        for i in range(CW[l]):
            for j in range(nb):
                if i+j<h:
                    p+=sgn*(((a[:,l]>>i)&(Pv>>j)&1)<<(i+j))
    p+=row['k']
    lo,hi=integer_intervals(RATIO)
    assert np.all(p[1:N+1]>=lo) and np.all(p[1:N+1]<=hi)
    return p.astype(np.uint64)<<(64-EXP)

def certify(c,row):
    p=expected(row)
    planes=[0]*64
    exact_phase(c,planes,1)
    for i,b in enumerate(planes):
        assert b==pack((p>>i)&1),('phase bit',i)
    return True

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='joint-filtration.kmx')
    p.add_argument('--receipt',default='joint-filtration-receipt.json')
    args=p.parse_args()
    words=support_center()
    feasible=feasible_cuts(words)
    assert feasible[0]['removed_products']>0
    # Exact certificate provides 10% real-phase slack; reserve a further
    # tiny factor for uint64 rounding of the official target/tolerance.
    margin=float((1-RATIO)/F(D*2048))*0.999
    choices=[]
    for cut in feasible[:4]:
        w=cut_words(words,cut['h1'],cut['h2'])
        estimate,plans,cap=select_center(w,margin)
        raw=corrected(build_center(w,plans),cut['k'])
        choices.append((estimate,raw,cut,cap))
    choices.sort(key=lambda x:x[0])
    candidates=[]
    # Compile two shortlisted cuts with exact affine reduction and
    # measurement contractions, rather than assuming proxy ordering.
    for _,raw,cut,cap in choices[:2]:
        c,res=optimize(raw,margin)
        candidates.append((res['selected']['score_proxy'],c,cut,'affine',res['selected'],res['relations']))
        d,s=ContractionCompiler(raw).run()
        ops,collection=collect(d)
        e=Circuit();e.used=d.used.copy();e.ops=ops
        for name,candidate,stats in [('rank_contraction',d,s),('rank_collected',e,dict(s,**collection))]:
            r=cost_proxy(candidate,candidate.ops,margin)
            candidates.append((r['score_proxy'],candidate,cut,name,r,stats))
    _,c,cut,mode,row,stats=min(candidates,key=lambda x:x[0])
    assert certify(c,cut)
    save_ops(c.ops,args.out)
    receipt=dict(mode=mode,selected=row,cut=cut,feasible_pairs=len(feasible),cut_cap=CAP,
        certified_relative_tolerance_ratio=str(RATIO),phase_grid_exponent=EXP,
        rank_or_affine_stats=stats,shortlist=[t[2] for t in choices],
        alternatives=[dict(mode=m,cut=t,**r) for _,_,t,m,r,_ in candidates],
        valid_inputs=N,all_basis_inputs=1<<W,all_branches_certified=True,
        exact_phase_equality_to_filtered_integer_formula=True,
        sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(receipt,f,indent=2)
    print(json.dumps(receipt),flush=True)
