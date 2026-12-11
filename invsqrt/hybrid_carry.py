"""INV-044: mixed clean/borrowed carry network for reversible controlled addition."""
import horner_window as hw
from direct_window import *

def clean_majority(c,a,y,t,q):
    # q initially zero; q ^= majority(a,y,t); restore a,y,t.
    c.add('CX',a,q)
    c.add('CX',a,t);c.add('CX',a,y)
    c.add('CCX',t,y,q)
    c.add('CX',a,y);c.add('CX',a,t)

def hybrid_add(c,ctrl,A,Y,carry,clean):
    n=len(Y);assert len(A)==n
    assert len(set([ctrl,*A,*Y,carry,*clean.values()]))==2*n+2+len(clean)
    carries=[carry]
    for j in range(n-1):
        a,y,t=A[j],Y[j],carries[j]
        if j in clean:
            q=clean[j];clean_majority(c,a,y,t,q);carries.append(q)
        else:
            maj(c,a,y,t);carries.append(a)
    def toggle(j):
        a,t=A[j],carries[j]
        c.add('CX',a,t);c.add('CCX',ctrl,t,Y[j]);c.add('CX',a,t)
    toggle(n-1)
    for j in range(n-2,-1,-1):
        a,y,t=A[j],Y[j],carries[j]
        if j in clean:
            # XOR majority again. The CCX is a literal clean-target
            # erasure after the affine prefix and is eligible for HMR/CZ.
            clean_majority(c,a,y,t,carries[j+1])
        else:
            c.add('CCX',t,y,a);c.add('CX',a,t);c.add('CX',a,y)
        toggle(j)

def test_hybrid():
    cases=0
    for n in range(1,6):
        A=list(range(n));Y=list(range(n,2*n));e=2*n;carry=e+1
        x=np.arange(1<<(2*n+1),dtype=np.uint64);size=len(x);mask=(1<<size)-1
        for subset in range(1<<(n-1)):
            clean={j:carry+1+i for i,j in enumerate(j for j in range(n-1) if subset>>j&1)}
            c=Circuit();hybrid_add(c,e,A,Y,carry,clean)
            assert sum(o[0]=='CCX' for o in c.ops)==3*n-2
            wires=[pack((x>>i)&1) for i in range(2*n+1)]+[0]*(1+len(clean))
            before=wires.copy();replay(c.ops,wires,mask)
            expected=((x>>n)&((1<<n)-1))+((x>>e)&1)*(x&((1<<n)-1))
            assert wires[:n]==before[:n] and wires[e:]==before[e:]
            assert wires[n:2*n]==[pack((expected>>i)&1) for i in range(n)]
            replay(reversed(c.ops),wires,mask);assert wires==before
            cases+=size
    return cases

EXTRA=0
ORIENT='space'
PLACEMENT='low'
COUNT=0

def hybrid_window(c,ar,A,B,Y,cut,negative=False,signed_b=False):
    global COUNT
    assert not signed_b
    opts=[]
    for a,b in ((A,B),(B,A)):
        ccx,pad,rows=metrics(a,b,Y,cut)
        # Borrow the unused zero padding in each row, and optionally
        # reserve a small fixed number of additional clean carry bits.
        caps=[min(width-1,take,pad+EXTRA-(width-take))
              for i,j,o,width,take in rows]
        savings=sum(caps)
        opts.append((pad,ccx-savings,rows,caps,a,b))
    key=(lambda x:(x[0],x[1])) if ORIENT=='space' else (lambda x:(x[1],x[0]))
    pad,_,rows,caps,A,B=min(opts,key=key)
    P=ar.take(pad+EXTRA);carry=ar.take(1)
    for (i,j0,o,width,take),cap in zip(rows,caps):
        missing=width-take
        a=B[j0:j0+take]+P[:missing]
        pos=list(range(min(width-1,take)))
        if PLACEMENT=='high':pos=pos[::-1]
        clean=dict(zip(pos[:cap],P[missing:missing+cap]))
        COUNT+=len(clean)
        start=mark(c);hybrid_add(c,A[i],a,Y[o:],carry[0],clean)
        if negative:c.ops[start:]=list(reversed(since(c,start)))
    ar.free(P,carry)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='hybrid-carry.kmx')
    p.add_argument('--receipt',default='hybrid-carry-receipt.json')
    args=p.parse_args()
    checks=dict(hybrid_adder_states=test_hybrid())
    print(json.dumps(checks),flush=True)
    lo,hi=hw.intervals();margin=float(F(1,10*D*2048));candidates=[]
    old=hw.mul_window;history=[]
    try:
        hw.mul_window=hybrid_window
        for spec in hw.SPECS:
            fitout=hw.fit(*spec,lo,hi)
            if fitout is None:continue
            table,tab,info=fitout
            for split in (False,True):
                for extra in (0,2,4,8):
                    EXTRA=extra
                    for orient in ('space','ccx'):
                        ORIENT=orient
                        for place in ('low','high'):
                            PLACEMENT=place;COUNT=0
                            c,stages=hw.build_horner(table,info,split)
                            raw=cost_proxy(c,c.ops,margin)
                            # Each designated clean majority permits one
                            # clearing substitution in each direction.
                            estimate=raw['score_proxy']-2*COUNT*raw['Q']
                            entry=dict(spec=info,split=split,extra=extra,orientation=orient,
                               placement=place,raw=raw,designated_carries=COUNT,
                               estimate=estimate,stages=stages)
                            history.append(entry);candidates.append((estimate,c,tab,entry))
    finally:hw.mul_window=old
    candidates.sort(key=lambda t:t[0])
    # Include the best candidate for each extra-width budget so that
    # a rough estimate cannot eliminate all low-space or high-space cases.
    short=[];seen=set()
    for extra in (0,2,4,8):
        pool=[x for x in candidates if x[3]['extra']==extra]
        for _,c,tab,e in pool:
            key=hashlib.sha256(repr(c.ops).encode()).hexdigest()
            if key not in seen:
                short.append((c,tab,e));seen.add(key);break
    for _,c,tab,e in candidates:
        if len(short)>=6:break
        key=hashlib.sha256(repr(c.ops).encode()).hexdigest()
        if key not in seen:short.append((c,tab,e));seen.add(key)
    tested=[]
    for c,tab,e in short:
        ops,_,erased=replay_cert(c,True);c.ops=ops
        row=cost_proxy(c,ops,margin)
        print(json.dumps(dict(architecture=e,selected=row,erased=erased)),flush=True)
        tested.append((row['score_proxy'],c,tab,e,row,erased))
    _,c,tab,e,row,erased=min(tested,key=lambda x:x[0])
    certify(c,tab);save_ops(c.ops,args.out)
    receipt=dict(mode='hybrid_clean_carry',selected=row,architecture=e,
       erased=erased,tests=checks,valid_inputs=N,all_basis_inputs=1<<W,
       exact_phase_equality=True,all_branches_certified=True,
       architectures_screened=len(history),
       alternatives=[dict(architecture=a,selected=q,erased=z) for _,_,_,a,q,z in tested],
       sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(receipt,f,indent=2)
    print(json.dumps(receipt),flush=True)
