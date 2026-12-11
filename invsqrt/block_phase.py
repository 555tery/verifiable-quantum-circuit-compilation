"""INV-047: disjoint weight blocks, deferred cleanup, split-slope fine phase."""
import split_slope as ss
import horner_window as hw
import direct_window as dw
import hybrid_carry as hc
from deferred_lookup import Deferred,vector_load
from split_slope import *

def blocks(na,nb,h,b):
    # h may be negative; the resulting shift is included in each weight.
    end=na+nb-1-h
    out=[]
    for lo in range(max(0,-h),end,b):
        hi=min(lo+b,end)
        counts=[sum(1 for i in range(na) if 0<=h+lo+j-i<nb)
                for j in range(hi-lo)]
        total=sum(v<<j for j,v in enumerate(counts))
        if total:out.append((lo,hi,total.bit_length()))
    return out

def rows(na,nb,h,lo,hi,n):
    out=[]
    for i in range(na):
        j0=max(0,h+lo-i);j1=min(nb,h+hi-i)
        if j0>=j1:continue
        off=i+j0-h-lo
        assert off>=0 and off+j1-j0<=n
        out.append((i,j0,j1,off))
    return out

def block_add(c,ar,A,B,Y,h,lo,hi,kind):
    n=len(Y);opts=[]
    for a,b in ((A,B),(B,A)):
        rr=rows(len(a),len(b),h,lo,hi,n)
        pad=max([n-o-(j1-j0) for i,j0,j1,o in rr]+[0])
        cost=sum(3*(n-o)-2 for i,j0,j1,o in rr)
        opts.append((pad,cost,a,b,rr))
    pad,_,A,B,rr=min(opts,key=lambda x:(x[0],x[1]))
    carry=ar.take(1)
    if kind=='direct':
        P=ar.take(pad)
        for i,j0,j1,o in rr:
            a=B[j0:j1]+P[:n-o-(j1-j0)]
            dw.controlled_add(c,A[i],a,Y[o:],carry[0])
        ar.free(P)
    else:
        T=ar.take(n)
        for i,j0,j1,o in rr:
            start=mark(c)
            for j in range(j0,j1):c.add('CCX',A[i],B[j],T[j-j0])
            prep=since(c,start)
            add_mod(c,T[:n-o],Y[o:],carry[0])
            undo(c,prep)
        ar.free(T)
    ar.free(carry)

def test_blocks():
    total=0
    for na,nb in ((2,3),(3,3),(4,2)):
        A=list(range(BASE,BASE+na));B=list(range(A[-1]+1,A[-1]+1+nb))
        x=np.arange(1<<(na+nb),dtype=np.uint64);a=x&((1<<na)-1);b=x>>na
        mask=(1<<len(x))-1
        for h in range(-1,na+nb):
            for width in (1,2,3,5):
                acc=np.zeros_like(x)
                for lo,hi,n in blocks(na,nb,h,width):
                    val=np.zeros_like(x)
                    for i in range(na):
                        for j in range(nb):
                            if lo<=i+j-h<hi:
                                val+=(((a>>i)&1)&((b>>j)&1))<<(i+j-h-lo)
                    assert int(val.max())<(1<<n)
                    acc+=val<<lo
                    for kind in ('direct','buffer'):
                        ar=Arena();ar.busy.update(A+B);Y=ar.take(n);c=Circuit()
                        block_add(c,ar,A,B,Y,h,lo,hi,kind)
                        wires=[0]*max(c.summary()['qubits'],max(A+B+Y)+1)
                        for j,q in enumerate(A+B):wires[q]=pack((x>>j)&1)
                        before=wires.copy();replay(c.ops,wires,mask)
                        assert all(wires[q]==pack((val>>j)&1) for j,q in enumerate(Y))
                        assert all(wires[q]==before[q] for q in range(len(wires)) if q not in Y)
                        replay(reversed(c.ops),wires,mask);assert wires==before
                        total+=len(x)
                assert np.array_equal(acc,ss.keep_ext(a,b,h))
    return total

def product_phase_blocks(c,ar,A,B,h,width,e,kind):
    plan=blocks(len(A),len(B),h,width)
    for lo,hi,n in plan:
        Y=ar.take(n);start=mark(c)
        block_add(c,ar,A,B,Y,h,lo,hi,kind)
        pre=since(c,start)
        ss.phased(c,ar,Y,e-lo,-1)
        undo(c,pre);ar.free(Y)
    return plan

def build(table,info,kind,width,mode,load_l):
    c=Circuit();ar=Arena();stages={}
    k,p,d1,d2,t,r=map(info.get,('k','p','d1','d2','t','r'))
    wA,wB,wC,wJ=info['widths'];m0,m1=info['low_window'],info['high_window']
    Z=list(range(r));e=35+p;de=Deferred(k)
    fn=dw.direct_window if kind=='direct' else hw.mul_window
    def load(values,regs):vector_load(c,ar,k,values,regs,load_l)
    def stage(name,start):
        ops=since(c,start);stages[name]=dict(CCX=sum(o[0]=='CCX' for o in ops),
                         operations=len(ops),peak=c.summary()['qubits'])
    start=mark(c)
    for op in Normalizer(0).build().ops:c.add(*op)
    normops=since(c,start);stage('normalize',start)
    bc={row:(v[1],v[2]) for row,v in table.items()}
    co={row:(v[2],0) for row,v in table.items()}
    start=mark(c);H=ar.take(wB);C2=ar.take(wC)
    load(bc,(H,C2));fn(c,ar,C2,Z,H,r+d1-d2,negative=True)
    de.measure(c,co,(C2,[]));ar.free(C2);stage('small_slope',start)
    start=mark(c)
    if width:
        lowplan=product_phase_blocks(c,ar,H,Z,r-d1,width,e,kind)
    else:
        L=ar.take(m0);p0=mark(c);fn(c,ar,H,Z,L,r-d1)
        lp=since(c,p0);ss.phased(c,ar,L,e,-1);undo(c,lp);ar.free(L)
        lowplan=[(0,m0,m0)]
    stage('low_product_phase',start)
    start=mark(c);C2=ar.take(wC);load(co,(C2,[]))
    fn(c,ar,C2,Z,H,r+d1-d2)
    de.measure(c,bc,(H,C2));ar.free(H,C2);stage('restore_slope',start)
    start=mark(c);J=ar.take(wJ)
    jv={row:(v[3],0) for row,v in table.items()}
    if mode=='blocked':
        load(jv,(J,[]))
        highplan=product_phase_blocks(c,ar,J,Z,r-d1-t,width or 6,e,kind)
        de.measure(c,jv,(J,[]));ar.free(J)
        vals={row:v[0] for row,v in table.items()};exponent=e
    else:
        highplan=[]
        if mode=='fused':
            av={row:v[0] for row,v in table.items()};aw=wA
        else:
            vals={row:(v[0]>>m1)-1 for row,v in table.items()}
            assert all(v>=0 for v in vals.values())
            av={row:v[0]-(vals[row]<<m1) for row,v in table.items()};aw=m1+1
            exponent=e-m1
        A=ar.take(aw)
        aj={row:(av[row],v[3]) for row,v in table.items()}
        load(aj,(A,J))
        p0=mark(c);ss.mul_ext(c,ar,fn,J,Z,A,r-d1-t,negative=True)
        ap=since(c,p0);ss.phased(c,ar,A,e);undo(c,ap)
        de.measure(c,aj,(A,J));ar.free(A,J)
    stage('high_product_phase',start)
    if mode!='fused':
        start=mark(c);B=ar.take(max(v.bit_length() for v in vals.values()))
        bv={row:(v,0) for row,v in vals.items()}
        load(bv,(B,[]));ss.phased(c,ar,B,exponent)
        de.measure(c,bv,(B,[]));ar.free(B);stage('constant_phase',start)
    start=mark(c);de.correct(c,ar,4);stage('joint_correction',start)
    undo(c,normops);assert ar.busy==set(range(BASE))
    return c,stages,dict(low=lowplan,high=highplan)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='block-phase.kmx')
    p.add_argument('--receipt',default='block-phase-receipt.json')
    args=p.parse_args()
    checks=dict(block_circuit_states=test_blocks())
    print(json.dumps(checks),flush=True)
    lo,hi=ss.fine_intervals(5);margin=float(F(1,10*D*2048));best={};n=0
    for spec in (ss.SPECS[0],ss.SPECS[2],ss.SPECS[4],ss.SPECS[-1]):
        out=ss.fit_split(*spec,lo,hi)
        if out is None:continue
        table,tab,info=out
        for width in (0,4,6,9):
            for mode in ('fused','guard','blocked'):
                for kind in ('direct','buffer'):
                    for l in (0,3):
                        c,stages,plan=build(table,info,kind,width,mode,l)
                        raw=cost_proxy(c,c.ops,margin);n+=1
                        entry=dict(spec=info,width=width,mode=mode,arithmetic=kind,
                                   load_l=l,raw=raw,stages=stages,plan=plan)
                        # Retain strongest raw candidate for each width and
                        # arithmetic family, not all large circuit objects.
                        key=(width,kind)
                        if key not in best or raw['score_proxy']<best[key][0]:
                            best[key]=(raw['score_proxy'],c,tab,entry)
    tested=[]
    for _,c,tab,entry in best.values():
        ops,_,erased=replay_cert(c,True);c.ops=ops
        row=cost_proxy(c,ops,margin)
        print(json.dumps(dict(architecture=entry,selected=row,erased=erased)),flush=True)
        tested.append((row['score_proxy'],c,tab,entry,row,erased))
    _,c,tab,entry,row,erased=min(tested,key=lambda x:x[0])
    ss.certify_fine(c,tab,entry['spec']['p']);save_ops(c.ops,args.out)
    receipt=dict(mode='disjoint_weight_blocks_deferred',selected=row,architecture=entry,
       erased=erased,tests=checks,valid_inputs=N,all_basis_inputs=1<<W,
       exact_phase_equality=True,all_branches_certified=True,architectures_screened=n,
       alternatives=[dict(architecture=a,selected=q,erased=z) for _,_,_,a,q,z in tested],
       sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(receipt,f,indent=2)
    print(json.dumps(receipt),flush=True)
