"""INV-055: midpoint-folded triangular square and independent linear phase.
No variable Horner slope is computed or restored.
"""
import signed_window as sw
import signed_radix as sr
import streamed_digits as sd
import block_phase as bp
from split_slope import *
from deferred_lookup import Deferred,vector_load

SPECS=((6,2,3,-2),(7,2,3,0),(7,2,3,1),(7,1,2,1),
       (8,2,3,1),(8,2,3,2),(8,3,4,2),(9,2,3,2))

def square(z,r,h):
    out=np.zeros_like(z)
    for i in range(r):
        if i==0:
            if h<=1:out+=(z&1)<<(1-h)
        else:
            if 2*i>=h:out+=((z>>i)&1)<<(2*i-h)
            if i>=h:out+=((z>>i)&1)<<(i-h)
        for j in range(i+1,r):
            if i+j+1>=h:out+=(((z>>i)&1)&((z>>j)&1))<<(i+j+1-h)
    return out

def fit(k,d1,d2,delta,lo,hi):
    p=5;r=20-k;h=r+delta;z=np.arange(1<<r,dtype=np.int64)
    half=1<<(r-1);v=np.where(z>=half,z-half,half-1-z)
    assert np.all(z*z==((1<<r)-1)*z-half*(half-1)+v*(v+1))
    U=square(v,r-1,h);wU=int(U.max()).bit_length()
    table={};tab=np.zeros(1<<W,dtype=np.uint64);widths=[0]*3
    mL=mQ=0;worst=0;span=1<<60
    for row in range(1<<k,4<<k):
        a,b,c=hw.coeff(k,row,p);b=(b+(1<<d1)//2)>>d1;c=(c+(1<<d2)//2)>>d2
        b-=round(F(c*((1<<r)-1),1<<(r+d1-d2)))
        assert b>=0
        Q=keep_ext(c,U,2*r-d2-h)
        L=sw.signed_keep(b,z,r-d1,'positive_two')
        if int(L.min())<0:return None
        N0=L-Q;s=(row<<r)-hw.V0;l=lo[s:s+len(z)];u=hi[s:s+len(z)]
        mn=int(np.max(l+N0));mx=int(np.min(u+N0))
        if mn>mx:return None
        A=(mn+mx)//2;q=A-N0
        assert np.all(q>=l) and np.all(q<=u) and np.all(q>=0)
        table[row]=(A,b,c);span=min(span,mx-mn)
        widths=[max(w,v.bit_length()) for w,v in zip(widths,table[row])]
        mL=max(mL,int(L.max()).bit_length());mQ=max(mQ,int(Q.max()).bit_length())
        V=(row<<r)+z;worst=max(worst,float(np.max(np.abs(q/32-C/np.sqrt(V))*D*np.sqrt(V)/C)))
        tab[row<<r:(row+1)<<r]=q.astype(np.uint64)
    return table,tab,dict(k=k,p=p,d1=d1,d2=d2,r=r,h=h,delta=delta,widths=widths,
             square_width=wU,linear_width=mL,quadratic_width=mQ,minspan=span,
             worst_ratio=worst,normalized_points=hw.V1-hw.V0,exact_integer_intervals=True)

def square_add(c,ar,Z,Y,h):
    n=len(Y);T=ar.take(n);carry=ar.take(1)[0]
    for i,a in enumerate(Z):
        terms=[]
        if i==0:
            if h<=1<h+n:terms.append((1-h,None))
        else:
            if h<=i<h+n:terms.append((i-h,None))
            if h<=2*i<h+n:terms.append((2*i-h,None))
        for j in range(i+1,len(Z)):
            if h<=i+j+1<h+n:terms.append((i+j+1-h,Z[j]))
        if not terms:continue
        lo=terms[0][0];s0=mark(c)
        for pos,b in terms:
            if b is None:c.add('CX',a,T[pos-lo])
            else:c.add('CCX',a,b,T[pos-lo])
        pre=since(c,s0);add_mod(c,T[:n-lo],Y[lo:],carry);undo(c,pre)
    ar.free(T,[carry])

def test_square():
    cases=0
    for r in range(1,7):
        Z=list(range(BASE,BASE+r));x=np.arange(1<<r,dtype=np.int64);mask=(1<<len(x))-1
        for h in range(2*r):
            val=square(x,r,h);assert np.all((val<<h)<=x*(x+1))
            n=max(1,int(val.max()).bit_length())
            ar=Arena();ar.busy.update(Z);Y=ar.take(n);c=Circuit()
            square_add(c,ar,Z,Y,h)
            wires=[0]*max(c.summary()['qubits'],Y[-1]+1)
            for i,q in enumerate(Z):wires[q]=pack((x>>i)&1)
            before=wires.copy();replay(c.ops,wires,mask)
            assert all(wires[q]==pack((val>>i)&1) for i,q in enumerate(Y))
            assert all(wires[q]==before[q] for q in range(len(wires)) if q not in Y)
            replay(reversed(c.ops),wires,mask);assert wires==before
            cases+=len(x)
    return cases

def build(table,info,kind,chunk,load_l,quad_block):
    c=Circuit();ar=Arena();stages={}
    k,p,d1,d2,r,h=map(info.get,('k','p','d1','d2','r','h'))
    wA,wB,wC=info['widths'];m=info['linear_width'];Z=list(range(r));e=35+p
    fn=dw.direct_window if kind=='direct' else hw.mul_window
    de=Deferred(k)
    def load(values,regs):vector_load(c,ar,k,values,regs,load_l)
    def phase(A,den,sign=1):
        if len(A)>=11:sd.cyclic_phase(c,ar,A,den,sign)
        else:phased(c,ar,A,den,sign)
    def stage(name,start):
        ops=since(c,start);stages[name]=dict(CCX=sum(o[0]=='CCX' for o in ops),
                         operations=len(ops),peak=c.summary()['qubits'])
    start=mark(c)
    for op in Normalizer(0).build().ops:c.add(*op)
    normops=since(c,start);stage('normalize',start)
    # The square is a function only of z. Keep C live during its
    # product and inverse, then measure it once; no restoration of H.
    start=mark(c);U=ar.take(info['square_width']);s0=mark(c)
    # Low bits are complemented iff the high residual bit is zero.
    for q in Z[:-1]:
        c.add('X',q);c.add('CX',Z[-1],q)
    square_add(c,ar,Z[:-1],U,h);sqops=since(c,s0)
    C2=ar.take(wC);cv={row:(v[2],0) for row,v in table.items()}
    load(cv,(C2,[]));stage('square_and_coefficient',start)
    start=mark(c);cut=2*r-d2-h
    if quad_block:
        for lo,hi,n in bp.blocks(len(C2),len(U),cut,quad_block):
            Y=ar.take(n);s0=mark(c)
            bp.block_add(c,ar,C2,U,Y,cut,lo,hi,kind)
            pre=since(c,s0);phase(Y,e-lo,1);undo(c,pre);ar.free(Y)
    else:
        Y=ar.take(info['quadratic_width']);s0=mark(c)
        mul_ext(c,ar,fn,C2,U,Y,cut)
        pre=since(c,s0);phase(Y,e,1);undo(c,pre);ar.free(Y)
    de.measure(c,cv,(C2,[]));ar.free(C2)
    undo(c,sqops);ar.free(U);stage('quadratic_phase_and_cleanup',start)
    # Linear product is signed-digit tabulated. Accumulate A0-L with
    # digit groups; no separate word B is required.
    start=mark(c)
    upper={row:(v[0]>>m)-1 for row,v in table.items()}
    assert all(v>=0 for v in upper.values())
    av={row:v[0]-(upper[row]<<m) for row,v in table.items()}
    assert all((1<<m)<=v<(2<<m) for v in av.values())
    fake={row:(0,0,v[1],0) for row,v in table.items()}
    plan,nflags=sw.groups(fake,'positive_two',chunk)
    A=ar.take(m+1)
    def part(group,forward,first=False,last=False):
        offset,desc,vals,n=group;Freg=ar.take(n)
        bv={row:(av[row] if first or last else 0,vals[row]) for row in table}
        load(bv,(A if first else [],Freg))
        s0=mark(c);sw.window_add(c,ar,Z,A,Freg,offset,desc,r-d1)
        if forward:c.ops[s0:]=list(reversed(since(c,s0)))
        de.measure(c,bv,(A if last else [],Freg));ar.free(Freg)
    for j,g in enumerate(plan):part(g,True,first=(j==0))
    phase(A,e)
    for j,g in enumerate(reversed(plan)):part(g,False,last=(j==len(plan)-1))
    ar.free(A);stage('linear_phase',start)
    start=mark(c);B=ar.take(max(v.bit_length() for v in upper.values()))
    bv={row:(v,0) for row,v in upper.items()}
    load(bv,(B,[]));phase(B,e-m);de.measure(c,bv,(B,[]));ar.free(B)
    stage('constant_phase',start)
    start=mark(c);de.correct(c,ar,4);stage('joint_correction',start)
    undo(c,normops);assert ar.busy==set(range(BASE))
    return c,stages,dict(flags=nflags,groups=[v[3] for v in plan])

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='folded-square.kmx')
    p.add_argument('--receipt',default='folded-square-receipt.json')
    args=p.parse_args()
    checks=dict(square_gate_states=test_square())
    print(json.dumps(checks),flush=True)
    lo,hi=fine_intervals(5);margin=float(F(1,10*D*2048));best={};n=0
    for spec in SPECS:
        out=fit(*spec,lo,hi)
        if out is None:continue
        table,tab,info=out;print(json.dumps(dict(classical=info)),flush=True)
        for chunk in (0,2,4):
            for kind in ('direct','buffer'):
                for qb in (0,7):
                    for l in (0,3):
                        c,stages,ds=build(table,info,kind,chunk,l,qb)
                        raw=cost_proxy(c,c.ops,margin);n+=1
                        entry=dict(spec=info,kind=kind,chunk=chunk,quad_block=qb,
                                   load_l=l,digits=ds,raw=raw,stages=stages)
                        key=(chunk,kind,qb)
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
    receipt=dict(mode='midpoint_folded_square',selected=row,architecture=e,
       erased=erased,tests=checks,valid_inputs=N,all_basis_inputs=1<<W,
       exact_phase_equality=True,all_branches_certified=True,architectures_screened=n,
       alternatives=[dict(architecture=a,selected=q,erased=z) for _,_,_,a,q,z in tested],
       sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(receipt,f,indent=2)
    print(json.dumps(receipt),flush=True)
