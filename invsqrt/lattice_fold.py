"""INV-056: common zero radix-four digits via exact lattice-constrained refit."""
import folded_square as fs
import signed_window as sw
import signed_radix as sr
from folded_square import *

# (p,k,d1,d2,delta,number of omitted low radix-four digits)
SPECS=((3,7,1,2,0,0),(3,7,2,3,0,0),(3,7,1,2,0,1),
       (3,8,1,2,1,1),(3,8,2,3,1,1),(3,9,2,3,2,1),
       (4,7,1,2,0,2),(4,8,1,2,1,2),
       (4,7,1,2,0,1),(4,8,2,3,1,1))

def fit_lattice(p,k,d1,d2,delta,g,lo,hi):
    r=20-k;h=r+delta;z=np.arange(1<<r,dtype=np.int64)
    half=1<<(r-1);v=np.where(z>=half,z-half,half-1-z)
    U=fs.square(v,r-1,h);wU=int(U.max()).bit_length()
    table={};tab=np.zeros(1<<W,dtype=np.uint64);widths=[0]*3
    mL=mQ=0;worst=0;span=1<<60;changed=0;active=0;maxadjust=0
    M=4**g;radius=max(2,M)
    for row in range(1<<k,4<<k):
        a,b,c=hw.coeff(k,row,p);b=(b+(1<<d1)//2)>>d1;c=(c+(1<<d2)//2)>>d2
        b-=round(F(c*((1<<r)-1),1<<(r+d1-d2)))
        assert b>=0
        Q=keep_ext(c,U,2*r-d2-h)
        s=(row<<r)-hw.V0;l=lo[s:s+len(z)];u=hi[s:s+len(z)]
        best=None
        for e in range(-radius,radius+1):
            B=b+e
            if B<0 or B%M:continue
            L=sw.signed_keep(B,z,r-d1,'positive_two')
            if int(L.min())<0:continue
            N0=L-Q;mn=int(np.max(l+N0));mx=int(np.min(u+N0))
            if mn>mx:continue
            score=(sum(d!=0 for d in sr.digits(B,'positive_two')),-(mx-mn),abs(e))
            if best is None or score<best[0]:best=(score,e,B,L,mn,mx)
        if best is None:return None
        score,e,B,L,mn,mx=best
        # The omitted low digits are identically zero for every address.
        # Move the common radix-four factor into the window cut.
        B0=B//M
        assert np.array_equal(L,sw.signed_keep(B0,z,r-d1-2*g,'positive_two'))
        A=(mn+mx)//2;q=A-L+Q
        assert np.all(q>=l) and np.all(q<=u) and np.all(q>=0)
        table[row]=(A,B0,c);span=min(span,mx-mn)
        widths=[max(w,v.bit_length()) for w,v in zip(widths,table[row])]
        mL=max(mL,int(L.max()).bit_length());mQ=max(mQ,int(Q.max()).bit_length())
        changed+=int(e!=0);active+=score[0];maxadjust=max(maxadjust,abs(e))
        V=(row<<r)+z;worst=max(worst,float(np.max(np.abs(q/(1<<p)-C/np.sqrt(V))*D*np.sqrt(V)/C)))
        tab[row<<r:(row+1)<<r]=q.astype(np.uint64)
    return table,tab,dict(k=k,p=p,d1=d1+2*g,d2=d2,r=r,h=h,delta=delta,widths=widths,
             base_d1=d1,common_zero_digits=g,search_radius=radius,
             changed_rows=changed,active_digits=active,maxadjust=maxadjust,
             square_width=wU,linear_width=mL,quadratic_width=mQ,minspan=span,
             worst_ratio=worst,normalized_points=hw.V1-hw.V0,exact_integer_intervals=True)

def test_shift():
    z=np.arange(64,dtype=np.int64);n=0
    for b in range(256):
        for g in (0,1,2,3):
            for h in range(10):
                assert np.array_equal(sw.signed_keep(b*4**g,z,h,'positive_two'),
                                      sw.signed_keep(b,z,h-2*g,'positive_two'))
                n+=len(z)
    return n

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='lattice-fold.kmx')
    p.add_argument('--receipt',default='lattice-fold-receipt.json')
    args=p.parse_args()
    checks=dict(radix_shift_cases=test_shift(),square_gate_states=fs.test_square())
    print(json.dumps(checks),flush=True)
    margin=float(F(1,10*D*2048));best={};n=0
    for precision in (3,4):
        lo,hi=fine_intervals(precision)
        for spec in SPECS:
            if spec[0]!=precision:continue
            out=fit_lattice(*spec,lo,hi)
            if out is None:continue
            table,tab,info=out;print(json.dumps(dict(classical=info)),flush=True)
            for chunk in (0,2,4):
                for kind in ('direct','buffer'):
                    for qb in (0,7):
                        for l in (0,3):
                            c,stages,ds=fs.build(table,info,kind,chunk,l,qb)
                            raw=cost_proxy(c,c.ops,margin);n+=1
                            entry=dict(spec=info,kind=kind,chunk=chunk,quad_block=qb,
                                       load_l=l,digits=ds,raw=raw,stages=stages)
                            key=(precision,info['common_zero_digits'],kind)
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
    receipt=dict(mode='lattice_constrained_folded_slope',selected=row,architecture=e,
       erased=erased,tests=checks,valid_inputs=N,all_basis_inputs=1<<W,
       exact_phase_equality=True,all_branches_certified=True,architectures_screened=n,
       alternatives=[dict(architecture=a,selected=q,erased=z) for _,_,_,a,q,z in tested],
       sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(receipt,f,indent=2)
    print(json.dumps(receipt),flush=True)
