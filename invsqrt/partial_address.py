"""INV-049: exact partial evaluation of product windows on an extended address."""
import split_slope as ss
import horner_window as hw
import direct_window as dw
import block_phase as bp
import streamed_digits as sd
from deferred_lookup import Deferred,vector_load
from split_slope import *

def ki(a,b,h):
    return sum(((a>>i)&1)*((b>>j)&1)*(1<<(i+j-h))
               for i in range(a.bit_length()) for j in range(b.bit_length()) if i+j>=h)

def test_identity():
    n=0
    for r in range(1,7):
        for g in range(r+1):
            l=r-g;mask=(1<<l)-1
            for a in range(16):
                for z in range(1<<r):
                    for h in range(-2,6):
                        assert ki(a,z,h)==ki(a,z&mask,h)+ki(a,z&~mask,h)
                        n+=1
    return n

def expand(values,g):
    return {(row<<g)+u:v for row,v in values.items() for u in range(1<<g)}

def partial(table,info,g,inner):
    r=info['r'];l=r-g;d1=info['d1'];d2=info['d2'];t=info['t']
    h1=r+d1-d2;h2=r-d1-t
    out={};mx=0
    for row,(A,B,C,J) in table.items():
        for u in range(1<<g):
            zhi=u<<l
            a=A-ki(J,zhi,h2)
            b=B-ki(C,zhi,h1) if inner else B
            assert a>=0 and b>=0
            out[(row<<g)+u]=(a,b,C,J)
            mx=max(mx,ki(J,(1<<l)-1,h2))
    m=max(1,mx.bit_length())
    return out,m

def build(table,info,ext,m,g,inner,kind,width,load_l):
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
    A=ar.take(m+1);J=ar.take(wJ)
    load(aj,(A,J),True);s0=mark(c)
    ss.mul_ext(c,ar,fn,J,Zlo,A,r-d1-t,negative=True)
    pre=since(c,s0);phase(A,e);undo(c,pre)
    erase(aj,(A,J),True);ar.free(A,J);stage('high_phase',start)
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
    p.add_argument('--out',default='partial-address.kmx')
    p.add_argument('--receipt',default='partial-address-receipt.json')
    args=p.parse_args()
    checks=dict(identity_cases=test_identity())
    print(json.dumps(checks),flush=True)
    lo,hi=ss.fine_intervals(5);margin=float(F(1,10*D*2048));best={};n=0
    for spec in (ss.SPECS[0],ss.SPECS[2],ss.SPECS[4]):
        out=ss.fit_split(*spec,lo,hi)
        if out is None:continue
        table,tab,info=out
        for g in (0,1,2,3):
            for inner in (False,True) if g else (False,):
                ext,m=partial(table,info,g,inner)
                for kind in ('direct','buffer'):
                    for width in (0,9):
                        for l in (0,3):
                            c,stages,labels=build(table,info,ext,m,g,inner,kind,width,l)
                            raw=cost_proxy(c,c.ops,margin);n+=1
                            entry=dict(spec=info,g=g,inner=inner,high_accumulator=m+1,
                                kind=kind,width=width,load_l=l,labels=labels,raw=raw,stages=stages)
                            key=(g,inner,kind)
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
    receipt=dict(mode='partial_address_evaluation',selected=row,architecture=e,
       erased=erased,tests=checks,valid_inputs=N,all_basis_inputs=1<<W,
       exact_phase_equality=True,all_branches_certified=True,architectures_screened=n,
       alternatives=[dict(architecture=a,selected=q,erased=z) for _,_,_,a,q,z in tested],
       sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(receipt,f,indent=2)
    print(json.dumps(receipt),flush=True)
