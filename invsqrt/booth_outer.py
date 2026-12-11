"""INV-052: local modified Booth recoding of the variable outer slope."""
import partial_address as pa
import signed_radix as sr
from partial_address import *

def booth_window(a,z,h):
    out=np.zeros_like(z);defect=np.zeros_like(z);w=int(np.max(a)).bit_length()
    def T(j):return z>>(h-j) if j<h else z<<(j-h)
    for j in range(0,w+1,2):
        prev=(a>>(j-1))&1 if j else 0
        low=(a>>j)&1;high=(a>>(j+1))&1
        out+=(prev+low-2*high)*T(j)
        defect+=high*(T(j+2)-T(j+1)-2*T(j))
    assert np.array_equal(out-defect,hw.keep(a,z,h))
    return out,defect

def booth_add(c,ar,A,Z,Y,h):
    # Unsigned A, extended by zeros at both ends.
    for j in range(0,len(A)+1,2):
        off=max(0,j-h);drop=max(0,h-j)
        if off>=len(Y) or drop>=len(Z):continue
        prev=A[j-1] if j else None
        low=A[j] if j<len(A) else None
        high=A[j+1] if j+1<len(A) else None
        en,tmp,two=ar.take(3);s0=mark(c)
        for q in (prev,low):
            if q is not None:c.add('CX',q,en)
        for q in (high,low):
            if q is not None:c.add('CX',q,tmp)
        c.add('X',en);c.add('CCX',en,tmp,two);c.add('X',en)
        for q in (high,low):
            if q is not None:c.add('CX',q,tmp)
        c.add('CX',two,en);prep=since(c,s0)
        sr.signed_digit(c,ar,Z[drop:],Y[off:],('wire',en),('wire',two),
                        ('const',0) if high is None else ('wire',high))
        undo(c,prep);ar.free([en,tmp,two])

def test_booth():
    cases=0
    for na,nz,ny in ((2,3,5),(3,3,6),(4,2,4),(5,4,8)):
        A=list(range(BASE,BASE+na));Z=list(range(A[-1]+1,A[-1]+1+nz))
        x=np.arange(1<<(na+nz),dtype=np.int64)
        a=x&((1<<na)-1);z=x>>na
        mask=(1<<len(x))-1
        for h in range(na+nz):
            val,_=booth_window(a,z,h)
            ar=Arena();ar.busy.update(A+Z);Y=ar.take(ny);c=Circuit()
            booth_add(c,ar,A,Z,Y,h)
            wires=[0]*max(c.summary()['qubits'],Y[-1]+1)
            for i,q in enumerate(A+Z):wires[q]=pack((x>>i)&1)
            before=wires.copy();replay(c.ops,wires,mask)
            assert all(wires[q]==pack((val>>i)&1) for i,q in enumerate(Y))
            assert all(wires[q]==before[q] for q in range(len(wires)) if q not in Y)
            replay(reversed(c.ops),wires,mask);assert wires==before
            cases+=len(x)
    return cases

def fit_booth(k,p,d1,d2,t,lo,hi):
    r=20-k;z=np.arange(1<<r,dtype=np.int64);widths=[0]*4
    m0=m1=0;worst=0;span=1<<60;table={}
    tab=np.zeros(1<<W,dtype=np.uint64)
    for row in range(1<<k,4<<k):
        a,b,c=hw.coeff(k,row,p);b=(b+(1<<d1)//2)>>d1;c=(c+(1<<d2)//2)>>d2
        cut1=r+d1-d2;cut2=r-d1
        P=hw.keep(c,z,cut1);om=c*z-(P<<cut1)
        bias=(int(om.min())+int(om.max())+(1<<cut1))//(2<<cut1)
        B=b-bias;J=(B>>t)-1;B0=B-(J<<t)
        if J<0 or int(P.max())>B0:return None
        H=B0-P;L0,defect=booth_window(H,z,cut2);L1=keep_ext(J,z,cut2-t);L=L0+L1
        assert np.min(L0)>=0
        start=(row<<r)-hw.V0;l=lo[start:start+len(z)];u=hi[start:start+len(z)]
        mn=int(np.max(l+L));mx=int(np.min(u+L))
        if mn>mx:return None
        A=min(mx,max(mn,a));q=A-L
        assert np.all(q>=l) and np.all(q<=u)
        assert np.all(q>=0)
        table[row]=(A,B0,c,J);span=min(span,mx-mn)
        widths=[max(w,v.bit_length()) for w,v in zip(widths,table[row])]
        m0=max(m0,int(L0.max()).bit_length());m1=max(m1,int(L1.max()).bit_length())
        V=(row<<r)+z
        worst=max(worst,float(np.max(np.abs(q/(1<<p)-C/np.sqrt(V))*D*np.sqrt(V)/C)))
        tab[row<<r:(row+1)<<r]=q.astype(np.uint64)
    return table,tab,dict(k=k,p=p,d1=d1,d2=d2,t=t,r=r,widths=widths,
             low_window=m0,high_window=m1,minspan=span,worst_ratio=worst,
             normalized_points=hw.V1-hw.V0,exact_integer_intervals=True)

def build(table,info,ext,m,g,inner,kind,width,load_l):
    c=Circuit();ar=Arena();stages={}
    k,p,d1,d2,t,r=map(info.get,('k','p','d1','d2','t','r'))
    wA,wB,wC,wJ=info['widths'];m0=info['low_window']
    Z=list(range(r));Zlo=Z[:r-g];e=35+p;de=Deferred(k+g)
    fn=dw.direct_window if kind=='direct' else hw.mul_window
    def load(values,regs,extended=False):
        vector_load(c,ar,k+g if extended else k,values,regs,load_l)
    def erase(values,regs,extended=False):
        de.measure(c,values if extended else pa.expand(values,g),regs)
    def phase(A,den,sign=1):
        if len(A)>=11:sd.cyclic_phase(c,ar,A,den,sign)
        else:ss.phased(c,ar,A,den,sign)
    def stage(name,start):
        ops=since(c,start);stages[name]=dict(CCX=sum(o[0]=='CCX' for o in ops),
                         operations=len(ops),peak=c.summary()['qubits'])
    start=mark(c)
    for op in Normalizer(0).build().ops:c.add(*op)
    normops=since(c,start);stage('normalize',start)
    bc={row:(v[1],v[2]) for row,v in (ext if inner else table).items()}
    co={row:(v[2],0) for row,v in table.items()}
    Zinner=Zlo if inner else Z
    start=mark(c);H=ar.take(wB);C2=ar.take(wC)
    load(bc,(H,C2),inner)
    fn(c,ar,C2,Zinner,H,r+d1-d2,negative=True)
    erase(co,(C2,[]));ar.free(C2);stage('partial_slope',start)
    start=mark(c)
    L=ar.take(m0);s0=mark(c)
    booth_add(c,ar,H,Z,L,r-d1)
    pre=since(c,s0);phase(L,e,-1);undo(c,pre);ar.free(L)
    stage('low_phase',start)
    start=mark(c);C2=ar.take(wC);load(co,(C2,[]))
    fn(c,ar,C2,Zinner,H,r+d1-d2)
    erase(bc,(H,C2),inner);ar.free(H,C2);stage('restore_slope',start)
    # A' includes all high-residual contributions of the constant slope J.
    # Only the low residual product is materialized in a guard accumulator.
    start=mark(c)
    upper={row:(v[0]>>m)-1 for row,v in ext.items()}
    assert all(v>=0 for v in upper.values())
    aj={row:(v[0]-(upper[row]<<m),v[3]) for row,v in ext.items()}
    assert all((1<<m)<=v[0]<(2<<m) for v in aj.values())
    A=ar.take(m+1)
    if width:
        packed,plan,nflags=sr.pack_digits({row:v[1] for row,v in aj.items()},'positive_two')
        av={row:(v[0],packed[row]) for row,v in aj.items()};J=ar.take(nflags)
        load(av,(A,J),True);s0=mark(c)
        assert r-d1-t<=0
        sr.signed_product(c,ar,Zlo,A,J,plan,t+d1-r)
        c.ops[s0:]=list(reversed(since(c,s0)))
    else:
        av=aj;J=ar.take(wJ)
        load(av,(A,J),True);s0=mark(c)
        ss.mul_ext(c,ar,fn,J,Zlo,A,r-d1-t,negative=True)
    pre=since(c,s0);phase(A,e);undo(c,pre)
    erase(av,(A,J),True);ar.free(A,J);stage('high_phase',start)
    start=mark(c);B=ar.take(max(v.bit_length() for v in upper.values()))
    bv={row:(v,0) for row,v in upper.items()}
    load(bv,(B,[]),True);phase(B,e-m);erase(bv,(B,[]),True)
    ar.free(B);stage('constant_phase',start)
    start=mark(c)
    maddr=k+g+2
    el=min((3,4,5),key=lambda a:2*(3*(1<<(maddr-a-2))-1)+2*((1<<a)-1-a))
    de.correct(c,ar,el);stage('joint_correction',start)
    undo(c,normops);assert ar.busy==set(range(BASE))
    return c,stages,de.next-1


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='booth-outer.kmx')
    p.add_argument('--receipt',default='booth-outer-receipt.json')
    args=p.parse_args()
    checks=dict(booth_gate_states=test_booth(),digit_macro_states=sr.test_macro())
    print(json.dumps(checks),flush=True)
    lo,hi=ss.fine_intervals(5);margin=float(F(1,10*D*2048));best={};n=0
    for spec in (ss.SPECS[0],ss.SPECS[2],ss.SPECS[4],ss.SPECS[-1]):
        out=fit_booth(*spec,lo,hi)
        if out is None:continue
        table,tab,info=out;print(json.dumps(dict(classical=info)),flush=True)
        for g in (0,1):
            ext,m=pa.partial(table,info,g,False)
            for kind in ('direct','buffer'):
                for high_signed in (0,1):
                    for l in (0,3):
                        c,stages,labels=build(table,info,ext,m,g,False,kind,high_signed,l)
                        raw=cost_proxy(c,c.ops,margin);n+=1
                        entry=dict(spec=info,g=g,kind=kind,high_signed=bool(high_signed),
                            load_l=l,labels=labels,raw=raw,stages=stages)
                        key=(g,kind,high_signed)
                        if key not in best or raw['score_proxy']<best[key][0]:
                            best[key]=(raw['score_proxy'],c,tab,entry)
    tested=[]
    for _,c,tab,e in best.values():
        ops,_,erased=replay_cert(c,True);c.ops=ops
        row=cost_proxy(c,ops,margin)
        print(json.dumps(dict(architecture=e,selected=row,erased=erased)),flush=True)
        tested.append((row['score_proxy'],c,tab,e,row,erased))
    _,c,tab,e,row,erased=min(tested,key=lambda x:x[0])
    ss.certify_fine(c,tab,e['spec']['p']);save_ops(c.ops,args.out)
    receipt=dict(mode='variable_booth_outer_window',selected=row,architecture=e,
       erased=erased,tests=checks,valid_inputs=N,all_basis_inputs=1<<W,
       exact_phase_equality=True,all_branches_certified=True,architectures_screened=n,
       alternatives=[dict(architecture=a,selected=q,erased=z) for _,_,_,a,q,z in tested],
       sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(receipt,f,indent=2)
    print(json.dumps(receipt),flush=True)
