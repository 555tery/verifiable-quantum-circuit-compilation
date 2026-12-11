"""INV-057: joint slope/curvature lattice refit for folded-square architecture."""
import lattice_fold as lf
from lattice_fold import *

# (p,k,d1,d2,delta,g,j): B divisible by 4**g and C divisible by 2**j.
SPECS=((3,7,1,2,0,1,1),(3,8,1,2,1,1,2),(3,8,2,3,1,1,2),
       (4,7,1,2,0,2,1),(4,8,1,2,1,2,2),(4,8,2,3,1,1,2),
       (4,9,2,3,2,1,3))

def multiples(center,radius,step):
    return range(max(0,((center-radius+step-1)//step)*step),center+radius+1,step)

def fit_joint(p,k,d1,d2,delta,g,j,lo,hi):
    r=20-k;h=r+delta;z=np.arange(1<<r,dtype=np.int64)
    half=1<<(r-1);v=np.where(z>=half,z-half,half-1-z)
    U=fs.square(v,r-1,h);wU=int(U.max()).bit_length()
    M=4**g;N0=2**j;radius=max(2,M)
    table={};tab=np.zeros(1<<W,dtype=np.uint64);widths=[0]*3
    mL=mQ=0;worst=0;span=1<<60;changedC=0;active=0
    for row in range(1<<k,4<<k):
        a,b0,c0=hw.coeff(k,row,p)
        b0=(b0+(1<<d1)//2)>>d1;c0=(c0+(1<<d2)//2)>>d2
        s=(row<<r)-hw.V0;l=lo[s:s+len(z)];u=hi[s:s+len(z)]
        best=None
        for C0 in multiples(c0,N0,N0):
            Q=keep_ext(C0//N0,U,2*r-d2-h-j)
            assert np.array_equal(Q,keep_ext(C0,U,2*r-d2-h))
            b=b0-round(F(C0*((1<<r)-1),1<<(r+d1-d2)))
            for B in multiples(b,radius,M):
                L=sw.signed_keep(B//M,z,r-d1-2*g,'positive_two')
                if int(L.min())<0:continue
                R=L-Q;mn=int(np.max(l+R));mx=int(np.min(u+R))
                if mn>mx:continue
                nactive=sum(d!=0 for d in sr.digits(B//M,'positive_two'))
                key=(-(mx-mn),nactive,abs(C0-c0),abs(B-b))
                if best is None or key<best[0]:best=(key,B,C0,L,Q,mn,mx)
        if best is None:return None
        key,B,C0,L,Q,mn,mx=best
        assert np.array_equal(L,sw.signed_keep(B,z,r-d1,'positive_two'))
        A=(mn+mx)//2;q=A-L+Q
        assert np.all(q>=l) and np.all(q<=u) and np.all(q>=0)
        table[row]=(A,B//M,C0//N0)
        widths=[max(w,v.bit_length()) for w,v in zip(widths,table[row])]
        span=min(span,mx-mn);mL=max(mL,int(L.max()).bit_length());mQ=max(mQ,int(Q.max()).bit_length())
        changedC+=int(C0!=c0);active+=key[1]
        V=(row<<r)+z;worst=max(worst,float(np.max(np.abs(q/(1<<p)-C/np.sqrt(V))*D*np.sqrt(V)/C)))
        tab[row<<r:(row+1)<<r]=q.astype(np.uint64)
    return table,tab,dict(k=k,p=p,d1=d1+2*g,d2=d2+j,r=r,h=h,delta=delta,widths=widths,
             base_d1=d1,base_d2=d2,common_zero_digits=g,common_zero_curvature_bits=j,
             changed_curvature_rows=changedC,active_digits=active,search_radius=radius,
             square_width=wU,linear_width=mL,quadratic_width=mQ,minspan=span,
             worst_ratio=worst,normalized_points=hw.V1-hw.V0,exact_integer_intervals=True)

def test_unsigned_shift():
    z=np.arange(64,dtype=np.int64);n=0
    for a in range(128):
        for j in range(4):
            for h in range(-2,10):
                assert np.array_equal(keep_ext(a<<j,z,h),keep_ext(a,z,h-j))
                n+=len(z)
    return n

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='joint-lattice.kmx')
    p.add_argument('--receipt',default='joint-lattice-receipt.json')
    args=p.parse_args()
    checks=dict(unsigned_shift_cases=test_unsigned_shift(),radix_shift_cases=lf.test_shift())
    print(json.dumps(checks),flush=True)
    margin=float(F(1,10*D*2048));best={};n=0
    for precision in (3,4):
        lo,hi=fine_intervals(precision)
        for spec in SPECS:
            if spec[0]!=precision:continue
            out=fit_joint(*spec,lo,hi)
            assert out is not None, spec
            table,tab,info=out;print(json.dumps(dict(classical=info)),flush=True)
            for chunk in (2,4):
                for kind in ('direct','buffer'):
                    for qb in (0,7):
                        for l in (0,3):
                            c,stages,ds=fs.build(table,info,kind,chunk,l,qb)
                            raw=cost_proxy(c,c.ops,margin);n+=1
                            entry=dict(spec=info,kind=kind,chunk=chunk,quad_block=qb,
                                       load_l=l,digits=ds,raw=raw,stages=stages)
                            key=(precision,info['common_zero_curvature_bits'],kind)
                            if key not in best or raw['score_proxy']<best[key][0]:
                                best[key]=(raw['score_proxy'],c,tab,entry)
    tested=[]
    for _,c,tab,e in best.values():
        ops,_,erased=replay_cert(c,True);c.ops=ops
        row=cost_proxy(c,ops,margin)
        print(json.dumps(dict(architecture=e,selected=row,erased=erased)),flush=True)
        tested.append((row['score_proxy'],c,tab,e,row,erased))
    _,c,tab,e,row,erased=min(tested,key=lambda x:x[0])
    certify_fine(c,tab,e['spec']['p']);save_ops(c.ops,args.out)
    receipt=dict(mode='joint_slope_curvature_lattice',selected=row,architecture=e,
       erased=erased,tests=checks,valid_inputs=N,all_basis_inputs=1<<W,
       exact_phase_equality=True,all_branches_certified=True,architectures_screened=n,
       alternatives=[dict(architecture=a,selected=q,erased=z) for _,_,_,a,q,z in tested],
       sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(receipt,f,indent=2)
    print(json.dumps(receipt),flush=True)
