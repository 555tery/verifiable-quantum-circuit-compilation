"""INV-050: exact table-addressed signed radix-four product.
Reuses certified fine-grid model; signed recoding only for unfiltered product.
"""
import partial_address as pa
from partial_address import *

def digits(j,policy):
    out=[]
    while j:
        d=j%4
        if d==3 or (d==2 and policy=='negative_two'):d-=4
        out.append(d);j=(j-d)//4
    return out

def pack_digits(values,policy):
    ds={row:digits(int(v),policy) for row,v in values.items()}
    n=max(map(len,ds.values()));words={row:0 for row in values}
    plan=[];k=0
    for i in range(n):
        d={row:(v[i] if i<len(v) else 0) for row,v in ds.items()}
        desc=[]
        for pred in (lambda x:x!=0,lambda x:abs(x)==2,lambda x:x<0):
            bits={row:int(pred(x)) for row,x in d.items()}
            if len(set(bits.values()))==1:desc.append(('const',next(iter(bits.values()))))
            else:
                desc.append(('wire',k))
                for row,b in bits.items():words[row]|=b<<k
                k+=1
        plan.append(desc)
    for row,v in values.items():
        total=0
        for i,desc in enumerate(plan):
            en,dbl,neg=[a if t=='const' else ((words[row]>>a)&1) for t,a in desc]
            total+=en*(1+dbl)*(1-2*neg)*(4**i)
        assert total==v
    return words,plan,k

def flag(f,reg):
    t,a=f
    return (t,a if t=='const' else reg[a])

def sign_flip(c,sgn,Y):
    t,a=sgn
    for q in Y:
        if t=='wire':c.add('CX',a,q)
        elif a:c.add('X',q)

def signed_digit(c,ar,Z,Y,en,dbl,neg):
    if en==('const',0):return
    n=len(Y);src=Z[:n];s=len(src)
    pad=ar.take(n-s+(dbl!=('const',0)));carry=ar.take(1)[0]
    if dbl==('const',1):
        A=[pad[0]]+src[:n-1]
        A+=pad[1:1+n-len(A)]
        shiftops=[]
    elif dbl==('const',0):
        A=src+pad;shiftops=[]
    else:
        # A clean extra position receives the shifted-out bit even when
        # the source is truncated modulo the target width.
        A=src+pad
        start=mark(c)
        for i in range(s,0,-1):
            a,b=A[i-1],A[i]
            c.add('CX',a,b);c.add('CCX',dbl[1],b,a);c.add('CX',a,b)
        shiftops=since(c,start);A=A[:n]
    assert len(A)==n
    sign_flip(c,neg,Y)
    if en==('const',1):add_mod(c,A,Y,carry)
    else:dw.controlled_add(c,en[1],A,Y,carry)
    sign_flip(c,neg,Y)
    undo(c,shiftops);ar.free(pad,[carry])

def signed_product(c,ar,Z,Y,Freg,plan,offset):
    for i,desc in enumerate(plan):
        off=offset+2*i
        if off>=len(Y):continue
        signed_digit(c,ar,Z,Y[off:],*(flag(f,Freg) for f in desc))

def test_macro():
    # Exhaustively test generated gates for arbitrary data and control
    # words, including short addends and target truncation.
    cases=0
    for nz,ny in ((1,1),(2,3),(3,2),(4,4),(3,5)):
        Z=list(range(BASE,BASE+nz));Y=list(range(Z[-1]+1,Z[-1]+1+ny))
        Freg=list(range(Y[-1]+1,Y[-1]+4))
        for mode in ('variable','double','plain','negative'):
            ar=Arena();ar.busy.update(Z+Y+Freg);c=Circuit()
            en=('wire',Freg[0]);dbl=('wire',Freg[1]);neg=('wire',Freg[2])
            if mode=='double':dbl=('const',1)
            if mode=='plain':dbl=('const',0)
            if mode=='negative':neg=('const',1)
            signed_digit(c,ar,Z,Y,en,dbl,neg)
            x=np.arange(1<<(nz+ny+3),dtype=np.uint64)
            mask=(1<<len(x))-1;wires=[0]*max(c.summary()['qubits'],Freg[-1]+1)
            for i,q in enumerate(Z+Y+Freg):wires[q]=pack((x>>i)&1)
            before=wires.copy();replay(c.ops,wires,mask)
            z=x&((1<<nz)-1);y=(x>>nz)&((1<<ny)-1)
            a=(x>>(nz+ny))&1;b=(x>>(nz+ny+1))&1;d=(x>>(nz+ny+2))&1
            if dbl[0]=='const':b=dbl[1]
            if neg[0]=='const':d=neg[1]
            want=y.astype(np.int64)+a.astype(np.int64)*(1+np.asarray(b,dtype=np.int64))*(1-2*np.asarray(d,dtype=np.int64))*z.astype(np.int64)
            assert all(wires[q]==pack((want>>i)&1) for i,q in enumerate(Y))
            assert all(wires[q]==before[q] for q in range(len(wires)) if q not in Y)
            replay(reversed(c.ops),wires,mask);assert wires==before
            cases+=len(x)
    for policy in ('positive_two','negative_two'):
        for j in range(256):assert sum(d*4**i for i,d in enumerate(digits(j,policy)))==j
    return cases

def build_signed(table,info,ext,m,g,inner,kind,width,load_l,policy):
    c=Circuit();ar=Arena();stages={}
    k,p,d1,d2,t,r=map(info.get,('k','p','d1','d2','t','r'))
    wA,wB,wC,wJ=info['widths'];m0=info['low_window']
    Z=list(range(r));Zlo=Z[:r-g];e=35+p;de=Deferred(k+g)
    fn=dw.direct_window if kind=='direct' else hw.mul_window
    def load(values,regs,extended=False):
        vector_load(c,ar,k+g if extended else k,values,regs,load_l)
    def erase(values,regs,extended=False):
        de.measure(c,values if extended else expand(values,g),regs)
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
    if width:
        for lo,hi,n in bp.blocks(len(H),len(Z),r-d1,width):
            Y=ar.take(n);s0=mark(c)
            bp.block_add(c,ar,H,Z,Y,r-d1,lo,hi,kind)
            pre=since(c,s0);phase(Y,e-lo,-1);undo(c,pre);ar.free(Y)
    else:
        L=ar.take(m0);s0=mark(c);fn(c,ar,H,Z,L,r-d1)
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
    # Only the high product has a nonpositive cut; the inner/outer
    # truncated products cannot generally be signed-recoded unchanged.
    cut=r-d1-t;assert cut<=0
    packed,plan,nflags=pack_digits({row:v[1] for row,v in aj.items()},policy)
    av={row:(v[0],packed[row]) for row,v in aj.items()}
    A=ar.take(m+1);Freg=ar.take(nflags)
    load(av,(A,Freg),True);s0=mark(c)
    signed_product(c,ar,Zlo,A,Freg,plan,-cut)
    pre=since(c,s0);c.ops[s0:]=list(reversed(pre));pre=since(c,s0)
    phase(A,e);undo(c,pre)
    erase(av,(A,Freg),True);ar.free(A,Freg);stage('high_phase',start)
    start=mark(c);B=ar.take(max(v.bit_length() for v in upper.values()))
    bv={row:(v,0) for row,v in upper.items()}
    load(bv,(B,[]),True);phase(B,e-m);erase(bv,(B,[]),True)
    ar.free(B);stage('constant_phase',start)
    start=mark(c)
    maddr=k+g+2
    el=min((3,4,5),key=lambda a:2*(3*(1<<(maddr-a-2))-1)+2*((1<<a)-1-a))
    de.correct(c,ar,el);stage('joint_correction',start)
    undo(c,normops);assert ar.busy==set(range(BASE))
    return c,stages,de.next-1,dict(flags=nflags,digits=len(plan),plan=plan)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='signed-radix.kmx')
    p.add_argument('--receipt',default='signed-radix-receipt.json')
    args=p.parse_args()
    checks=dict(macro_states=test_macro(),digit_reconstructions=512)
    print(json.dumps(checks),flush=True)
    lo,hi=ss.fine_intervals(5);margin=float(F(1,10*D*2048));best={};n=0
    for spec in (ss.SPECS[0],ss.SPECS[2],ss.SPECS[4]):
        out=ss.fit_split(*spec,lo,hi)
        if out is None:continue
        table,tab,info=out
        for g in (0,1):
            ext,m=pa.partial(table,info,g,False)
            for kind in ('direct','buffer'):
                for width in (0,9):
                    for l in (0,3):
                        base,_,_=pa.build(table,info,ext,m,g,False,kind,width,l)
                        baseline=cost_proxy(base,base.ops,margin)
                        for policy in ('positive_two','negative_two'):
                            c,stages,labels,ds=build_signed(table,info,ext,m,g,False,kind,width,l,policy)
                            raw=cost_proxy(c,c.ops,margin);n+=1
                            entry=dict(spec=info,g=g,kind=kind,width=width,load_l=l,
                                policy=policy,digits=ds,labels=labels,raw=raw,binary_raw=baseline,stages=stages)
                            key=(g,kind,policy)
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
    receipt=dict(mode='signed_radix_four',selected=row,architecture=e,
       erased=erased,tests=checks,valid_inputs=N,all_basis_inputs=1<<W,
       exact_phase_equality=True,all_branches_certified=True,architectures_screened=n,
       alternatives=[dict(architecture=a,selected=q,erased=z) for _,_,_,a,q,z in tested],
       sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(receipt,f,indent=2)
    print(json.dumps(receipt),flush=True)
