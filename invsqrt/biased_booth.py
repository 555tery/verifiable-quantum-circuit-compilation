"""INV-053: biased independently phased Booth digit blocks."""
import booth_outer as bo
from booth_outer import *

def block_ranges(w,group,h):
    end=2*(w//2+1)
    return [(j,min(end,j+2*group),max(0,j-h)) for j in range(0,end,2*group)]

def block_value(a,z,h,j0,j1,l):
    out=np.zeros_like(z,dtype=np.int64)
    for j in range(j0,j1,2):
        prev=(a>>(j-1))&1 if j else 0
        d=prev+((a>>j)&1)-2*((a>>(j+1))&1)
        q=z>>(h-j) if j<h else z<<(j-h)
        out+=d*(q>>l)
    return out

def universal(w,r,h,group):
    plan=[];z=(1<<r)-1
    for j0,j1,l in block_ranges(w,group,h):
        coeff=[0]*w
        for j in range(j0,j1,2):
            q=(z>>(h-j) if j<h else z<<(j-h))>>l
            for b,d in ((j-1,1),(j,1),(j+1,-2)):
                if 0<=b<w:coeff[b]+=d*q
        bias=-sum(x for x in coeff if x<0)
        upper=sum(x for x in coeff if x>0)
        plan.append((j0,j1,l,bias,(bias+upper).bit_length()))
    return plan

def reachable(table,info,group):
    w=info['widths'][1];r=info['r'];h=r-info['d1']
    ranges=block_ranges(w,group,h);bounds=[[0,0] for _ in ranges]
    z=np.arange(1<<r,dtype=np.int64)
    for A,B,C2,J in table.values():
        H=B-hw.keep(C2,z,r+info['d1']-info['d2'])
        total=np.zeros_like(z)
        for i,(j0,j1,l) in enumerate(ranges):
            val=block_value(H,z,h,j0,j1,l)
            bounds[i][0]=min(bounds[i][0],int(val.min()))
            bounds[i][1]=max(bounds[i][1],int(val.max()))
            total+=val<<l
        assert np.array_equal(total,bo.booth_window(H,z,h)[0])
    plan=[(j0,j1,l,-mn,(mx-mn).bit_length()) for (j0,j1,l),(mn,mx) in zip(ranges,bounds)]
    return plan

def block_add(c,ar,A,Z,Y,h,j0,j1,l):
    # Unsigned A, extended by zeros at both ends.
    for j in range(j0,j1,2):
        off=max(0,j-h)-l;drop=max(0,h-j)
        assert off>=0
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


def test_blocks():
    total=0
    for w in range(1,7):
        for r in range(1,6):
            x=np.arange(1<<(w+r),dtype=np.int64)
            a=x&((1<<w)-1);z=x>>w
            for h in range(w+r):
                for g in range(1,5):
                    p=universal(w,r,h,g);v=np.zeros_like(z)
                    for j0,j1,l,bias,n in p:
                        val=block_value(a,z,h,j0,j1,l)
                        assert np.all(val+bias>=0) and np.all(val+bias<(1<<n))
                        v+=val<<l
                    assert np.array_equal(v,bo.booth_window(a,z,h)[0])
                    total+=len(x)
    return total

def test_gates():
    total=0
    for w,r in ((3,2),(4,3),(5,3)):
        A=list(range(BASE,BASE+w));Z=list(range(A[-1]+1,A[-1]+1+r))
        x=np.arange(1<<(w+r),dtype=np.int64);mask=(1<<len(x))-1
        a=x&((1<<w)-1);z=x>>w
        for h in range(w+r):
            for g in (1,2,3):
                for j0,j1,l,bias,n in universal(w,r,h,g):
                    if not n:continue
                    ar=Arena();ar.busy.update(A+Z);Y=ar.take(n);c=Circuit()
                    const(c,Y,bias);block_add(c,ar,A,Z,Y,h,j0,j1,l)
                    wires=[0]*max(c.summary()['qubits'],Y[-1]+1)
                    for i,q in enumerate(A+Z):wires[q]=pack((x>>i)&1)
                    before=wires.copy();replay(c.ops,wires,mask)
                    want=block_value(a,z,h,j0,j1,l)+bias
                    assert all(wires[q]==pack((want>>i)&1) for i,q in enumerate(Y))
                    assert all(wires[q]==before[q] for q in range(len(wires)) if q not in Y)
                    replay(reversed(c.ops),wires,mask);assert wires==before
                    total+=len(x)
    return total

def build_blocks(table,info,ext,m,g,inner,kind,width,load_l,plan):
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
    if plan is None:
        L=ar.take(m0);s0=mark(c)
        booth_add(c,ar,H,Z,L,r-d1)
        pre=since(c,s0);phase(L,e,-1);undo(c,pre);ar.free(L)
    else:
        valid=ar.take(1)[0];s0=mark(c)
        c.add('CX',W-1,valid);c.add('CX',W-2,valid);c.add('CCX',W-1,W-2,valid)
        validops=since(c,s0)
        for j0,j1,l,bias,n in plan:
            if not n:continue
            L=ar.take(n);s0=mark(c)
            for i,q in enumerate(L):
                if bias>>i&1:c.add('CX',valid,q)
            block_add(c,ar,H,Z,L,r-d1,j0,j1,l)
            pre=since(c,s0);phase(L,e-l,-1);undo(c,pre);ar.free(L)
        undo(c,validops);ar.free([valid])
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
    p.add_argument('--out',default='biased-booth.kmx')
    p.add_argument('--receipt',default='biased-booth-receipt.json')
    args=p.parse_args()
    checks=dict(block_identity_states=test_blocks(),block_gate_states=test_gates())
    print(json.dumps(checks),flush=True)
    lo,hi=ss.fine_intervals(5);margin=float(F(1,10*D*2048));best={};n=0
    for spec in (ss.SPECS[0],ss.SPECS[2],ss.SPECS[4],ss.SPECS[-1]):
        out=bo.fit_booth(*spec,lo,hi)
        if out is None:continue
        table,tab,info=out
        for group in (0,1,2,3,4):
            plan=reachable(table,info,group) if group else None
            bias=sum(b<<l for j0,j1,l,b,n0 in plan) if plan is not None else 0
            # Constant added to A exactly cancels biased negative phases.
            shifted={row:(v[0]+bias,*v[1:]) for row,v in table.items()}
            ext,m=pa.partial(shifted,info,0,False)
            print(json.dumps(dict(spec=info,group=group,plan=plan,total_bias=bias)),flush=True)
            for kind in ('direct','buffer'):
                for high_signed in (0,1):
                    for l in (0,3):
                        c,stages,labels=build_blocks(shifted,info,ext,m,0,False,kind,high_signed,l,plan)
                        raw=cost_proxy(c,c.ops,margin);n+=1
                        entry=dict(spec=info,group=group,plan=plan,total_bias=bias,
                            kind=kind,high_signed=bool(high_signed),load_l=l,labels=labels,raw=raw,stages=stages)
                        key=(group,kind)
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
    receipt=dict(mode='biased_booth_blocks',selected=row,architecture=e,
       erased=erased,tests=checks,valid_inputs=N,all_basis_inputs=1<<W,
       exact_phase_equality=True,all_branches_certified=True,architectures_screened=n,
       alternatives=[dict(architecture=a,selected=q,erased=z) for _,_,_,a,q,z in tested],
       sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(receipt,f,indent=2)
    print(json.dumps(receipt),flush=True)
