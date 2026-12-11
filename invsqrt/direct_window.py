"""INV-043: controlled ripple addition without a partial-product register."""
import horner_window as hw
from horner_window import *

def controlled_add(c,ctrl,A,Y,carry):
    # A and Y little-endian, A is restored, carry initially and finally 0.
    n=len(Y);assert len(A)==n and n>0
    assert len(set([ctrl,*A,*Y,carry]))==2*n+2
    for j in range(n-1):
        maj(c,A[j],Y[j],carry if j==0 else A[j-1])
    def toggle(j,t):
        c.add('CX',A[j],t)
        c.add('CCX',ctrl,t,Y[j])
        c.add('CX',A[j],t)
    toggle(n-1,carry if n==1 else A[-2])
    for j in range(n-2,-1,-1):
        t=carry if j==0 else A[j-1]
        # Inverse MAJ restores both A[j] and the carry, then Y[j].
        c.add('CCX',t,Y[j],A[j])
        c.add('CX',A[j],t)
        c.add('CX',A[j],Y[j])
        # Only the sum toggle is controlled; the carry network is not.
        toggle(j,t)

def test_adder():
    count=0
    for n in range(1,7):
        A=list(range(n));Y=list(range(n,2*n));ctrl=2*n;carry=ctrl+1
        c=Circuit();controlled_add(c,ctrl,A,Y,carry)
        assert sum(o[0]=='CCX' for o in c.ops)==3*n-2
        x=np.arange(1<<(2*n+1),dtype=np.uint64)
        size=len(x);mask=(1<<size)-1
        wires=[pack((x>>i)&1) for i in range(2*n+1)]+[0]
        before=wires.copy();replay(c.ops,wires,mask)
        expected=((x>>n)&((1<<n)-1))+((x>>ctrl)&1)*(x&((1<<n)-1))
        assert wires[:n]==before[:n] and wires[ctrl:]==before[ctrl:]
        assert wires[n:2*n]==[pack((expected>>i)&1) for i in range(n)]
        replay(reversed(c.ops),wires,mask);assert wires==before
        count+=size
    return count

def row_plan(na,nb,n,cut):
    rows=[]
    for i in range(na):
        j0=max(0,cut-i);offset=i+j0-cut
        if offset>=n or j0>=nb:continue
        width=n-offset;take=min(width,nb-j0)
        rows.append((i,j0,offset,width,take))
    return rows

def metrics(A,B,Y,cut):
    rows=row_plan(len(A),len(B),len(Y),cut)
    return sum(3*width-2 for i,j,o,width,take in rows),max([width-take for i,j,o,width,take in rows]+[0]),rows

ORIENTATION='minspace'
def direct_window(c,ar,A,B,Y,cut,negative=False,signed_b=False):
    assert not signed_b,'only unsigned Horner operands in this experiment'
    opts=[]
    for a,b in ((A,B),(B,A)):
        ccx,pad,rows=metrics(a,b,Y,cut)
        opts.append((ccx,pad,rows,a,b))
    key=(lambda x:(x[1],x[0])) if ORIENTATION=='minspace' else (lambda x:(x[0],x[1]))
    ccx,pad,rows,A,B=min(opts,key=key)
    P=ar.take(pad);carry=ar.take(1)
    for i,j0,offset,width,take in rows:
        a=B[j0:j0+take]+P[:width-take]
        start=mark(c)
        controlled_add(c,A[i],a,Y[offset:],carry[0])
        if negative:c.ops[start:]=list(reversed(since(c,start)))
    ar.free(P,carry)

def test_window():
    cases=0
    for na,nb,ny in ((3,4,5),(4,2,6),(2,5,3)):
        for cut in range(na+nb):
            for neg in (False,True):
                A=list(range(BASE,BASE+na));B=list(range(A[-1]+1,A[-1]+1+nb));Y=list(range(B[-1]+1,B[-1]+1+ny))
                ar=Arena();ar.busy.update(A+B+Y);c=Circuit()
                direct_window(c,ar,A,B,Y,cut,negative=neg)
                size=1<<(na+nb+ny)
                x=np.arange(size,dtype=np.uint64);mask=(1<<size)-1
                wires=[0]*max(c.summary()['qubits'],Y[-1]+1)
                for j,q in enumerate(A+B+Y):wires[q]=pack((x>>j)&1)
                before=wires.copy();replay(c.ops,wires,mask)
                a=x&((1<<na)-1);b=(x>>na)&((1<<nb)-1);y=x>>(na+nb)
                prod=hw.keep(a,b,cut).astype(np.uint64)
                result=y-prod if neg else y+prod
                assert all(wires[q]==pack((result>>j)&1) for j,q in enumerate(Y))
                assert all(wires[q]==before[q] for q in range(len(wires)) if q not in Y)
                cases+=size
    return cases

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='direct-window.kmx')
    p.add_argument('--receipt',default='direct-window-receipt.json')
    args=p.parse_args()
    checks=dict(adder_states=test_adder(),window_states=test_window())
    print(json.dumps(checks),flush=True)
    lo,hi=hw.intervals();margin=float(F(1,10*D*2048));candidates=[]
    old=hw.mul_window;history=[]
    try:
        for spec in hw.SPECS:
            fitout=hw.fit(*spec,lo,hi)
            if fitout is None:continue
            table,tab,info=fitout
            for split in (False,True):
                hw.mul_window=old
                base,st=hw.build_horner(table,info,split)
                baseline=cost_proxy(base,base.ops,margin)
                hw.mul_window=direct_window
                for orient in ('minspace','minccx'):
                    ORIENTATION=orient
                    c,stages=hw.build_horner(table,info,split)
                    row=cost_proxy(c,c.ops,margin)
                    entry=dict(spec=info,split=split,orientation=orient,raw=row,old_raw=baseline,stages=stages)
                    history.append(entry);print(json.dumps(entry),flush=True)
                    candidates.append((row['score_proxy'],c,tab,entry))
    finally:hw.mul_window=old
    assert candidates
    candidates.sort(key=lambda t:t[0])
    shortlist=[]
    # Distinct architectures, not duplicate orientation if identical gates.
    seen=set()
    for _,c,tab,entry in candidates:
        key=hashlib.sha256(repr(c.ops).encode()).hexdigest()
        if key in seen:continue
        seen.add(key);shortlist.append((c,tab,entry))
        if len(shortlist)==4:break
    tested=[]
    for c,tab,entry in shortlist:
        ops,_,erased=replay_cert(c,True);c.ops=ops
        row=cost_proxy(c,ops,margin)
        tested.append((row['score_proxy'],c,tab,entry,row,erased))
    _,c,tab,entry,row,erased=min(tested,key=lambda x:x[0])
    certify(c,tab);save_ops(c.ops,args.out)
    receipt=dict(mode='controlled_add_direct_window',selected=row,architecture=entry,
       erased=erased,tests=checks,valid_inputs=N,all_basis_inputs=1<<W,
       exact_phase_equality=True,all_branches_certified=True,
       alternatives=[dict(architecture=e,selected=q,erased=z) for _,_,_,e,q,z in tested],
       raw_history=history,
       sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(receipt,f,indent=2)
    print(json.dumps(receipt),flush=True)
