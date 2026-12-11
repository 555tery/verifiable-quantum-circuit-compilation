"""INV-041: double dyadic product window, signed residual and symmetric square."""
from newton_reference import *
from quadratic_qrom import replay_cert,save_ops

def omitted(A,B,na,nb,h):
    E=np.zeros_like(A,dtype=np.int64)
    for i in range(na):
        for j in range(max(0,min(nb,h-i))):
            E+=(((A>>i)&1)&((B>>j)&1))<<(i+j)
    lo,hi=int(E.min()),int(E.max())
    mid=(lo+hi+(1<<h))//(2<<h)
    return E,mid,lo,hi

def window_cases(r,ints,m,cwidth):
    v=np.arange(1<<20,1<<22,dtype=np.int64)
    a=np.empty_like(v)
    for start,h,I,S in ints:
        z=v[start-(1<<20):start+h-(1<<20)]&((1<<r)-1)
        a[start-(1<<20):start+h-(1<<20)]=(I-S*z)>>(r+8)
    a2=a*a;R0=(1<<(2*BSEED+20))-v*a2
    assert m<=2*BSEED+20
    low=(C*(10*D-9))**2;high=(C*(10*D+9))**2;dd=(10*D)**2
    def lower(x):
        d=dd*x;t=isqrt(low//d);return t+int(t*t*d<low)
    lo=np.fromiter((lower(x) for x in range(1<<20,1<<22)),dtype=np.int64,count=len(v))
    hi=np.fromiter((isqrt(high//(dd*x)) for x in range(1<<20,1<<22)),dtype=np.int64,count=len(v))
    out=[]
    for h,g in ((18,16),(20,16),(21,15),(22,12),(22,14)):
        n=m-h;k=K-h;mod=1<<n
        E,bias,L,H=omitted(v,a2,W,2*BSEED+1,h)
        rr=((-((v*a2-E)>>h)-bias+mod//2)&(mod-1))-mod//2
        dR=(rr<<h)-R0
        assert np.max(np.abs(dR))<=max(abs(L-(bias<<h)),abs(H-(bias<<h)))
        assert g<k and g<n
        E2,J,L2,H2=omitted(a,rr&(mod-1),BSEED+1,n,g)
        P=a*rr-E2+(J<<g)+(1<<(k-1))
        corr=P>>k
        # The signed top word fits exactly.
        assert np.min(corr)>=-(1<<(cwidth-1)) and np.max(corr)<1<<(cwidth-1)
        q=a*UNIT+corr
        bad=int(np.count_nonzero((q<lo)|(q>hi)))
        ratio=np.abs(q.astype(float)-C/np.sqrt(v))*D*np.sqrt(v)/C
        if bad:
            print(json.dumps(dict(h=h,g=g,bad=bad,worst_ratio=float(ratio.max()))),flush=True);continue
        assert np.all(q>=0) and np.all(q<=G)
        assert np.all(q[1:]<q[:-1])
        tab=np.zeros(1<<W,dtype=np.uint64);tab[1<<20:]=q.astype(np.uint64)
        spec=dict(h=h,g=g,n=n,k=k,cwidth=cwidth,bias=bias,bias2=J,
            residual_omission_bounds=[L,H],second_omission_bounds=[L2,H2],
            residual_max_error=int(np.max(np.abs(dR))),worst_ratio=float(ratio.max()),
            retained_first=sum(h<=i+j<m for i in range(W) for j in range(2*BSEED+1)),
            retained_second=sum(g<=i+j<k+cwidth for i in range(BSEED+1) for j in range(n)),
            normalized_points=len(v),all_integer_tolerance_checks=True)
        out.append((spec,tab))
        print(json.dumps(dict(classical_window=spec)),flush=True)
    return out

def symmetric_square(c,ar,A,Y):
    T=ar.take(len(Y));carry=ar.take(1)[0]
    for i,a in enumerate(A):
        lo=2*i
        if lo>=len(Y):break
        n=len(Y)-lo;start=mark(c)
        c.add('CX',a,T[0])
        for j in range(i+1,len(A)):
            pos=i+j+1-lo
            if pos<n:c.add('CCX',a,A[j],T[pos])
        prep=since(c,start);add_mod(c,T[:n],Y[lo:],carry);undo(c,prep)
    ar.free(T,[carry])

def mul_window(c,ar,A,B,Y,cut,negative=False,signed_b=False):
    """Truncated product in units 2^cut, modulo 2^len(Y).
    For signed B the sign bit has negative weight; only low *unsigned*
    terms below cut are omitted. Here cut < len(B), so no sign term lost.
    """
    assert not signed_b or cut<len(B)
    T=ar.take(len(Y));carry=ar.take(1)[0]
    for i,a in enumerate(A):
        j0=max(0,cut-i);offset=i+j0-cut
        if offset>=len(Y) or j0>=len(B):continue
        n=len(Y)-offset;start=mark(c)
        for j in range(j0,min(len(B),j0+n)):
            b=B[j];t=T[j-j0]
            if a==b:c.add('CX',a,t)
            else:c.add('CCX',a,b,t)
        if signed_b and n>len(B)-j0:
            for j in range(len(B)-j0,n):c.add('CX',T[len(B)-1-j0],T[j])
        prep=since(c,start)
        start=mark(c);add_mod(c,T[:n],Y[offset:],carry)
        if negative:c.ops[start:]=list(reversed(since(c,start)))
        undo(c,prep)
    ar.free(T,[carry])

def build_window(r,trie,ints,m,spec):
    c=Circuit();ar=Arena();stages={}
    def stage(name,start):
        ops=since(c,start);stages[name]=dict(CCX=sum(o[0]=='CCX' for o in ops),
                 operations=len(ops),peak=c.summary()['qubits'])
    start=mark(c);norm=Normalizer(0).build()
    for op in norm.ops:c.add(*op)
    stage('normalize',start);normops=since(c,start)
    start=mark(c);S=ar.take(BSEED+1)
    ni=max(r+8+len(S),max(v[0].bit_length() for v in trie.values()))
    ns=max(v[1].bit_length() for v in trie.values())
    A=ar.take(ni);B=ar.take(ns);flags=ar.take(max(d for d,p in trie))
    prepstart=mark(c);lookup(c,trie,A,B,flags)
    mul_acc(c,ar,B,list(range(r)),A,negative=True)
    seedprep=since(c,prepstart)
    copy(c,A[r+8:r+8+len(S)],S)
    undo(c,seedprep);ar.free(A,B,flags)
    seedops=since(c,start);stage('seed_compute',start)
    start=mark(c);R0=ar.take(spec['n']);A2=ar.take(2*BSEED+1)
    sqstart=mark(c);symmetric_square(c,ar,S,A2);sq=since(c,sqstart)
    const(c,R0,(-spec['bias'])&((1<<len(R0))-1))
    mul_window(c,ar,list(range(W)),A2,R0,spec['h'],negative=True)
    undo(c,sq);ar.free(A2)
    resops=since(c,start);stage('residual_compute',start)
    start=mark(c);k=spec['k']-spec['g']
    P=ar.take(k+spec['cwidth'])
    const(c,P,(1<<(k-1))+spec['bias2'])
    mul_window(c,ar,S,R0,P,spec['g'],signed_b=True)
    prodops=since(c,start);stage('correction_compute',start)
    start=mark(c);Q=ar.take(26);T=ar.take(26);carry=ar.take(1)
    Cbits=P[k:]
    for j,q in enumerate(Q):c.add('CX',Cbits[min(j,len(Cbits)-1)],q)
    copy(c,S,T[25-BSEED:])
    add_mod(c,T,Q,carry[0]);copy(c,S,T[25-BSEED:])
    qops=since(c,start);ar.free(T,carry);stage('output_integer',start)
    start=mark(c);phase_word(c,ar,Q);stage('phase',start)
    undo(c,qops);ar.free(Q)
    undo(c,prodops);ar.free(P)
    undo(c,resops);ar.free(R0)
    undo(c,seedops);ar.free(S)
    undo(c,normops);assert ar.busy==set(range(BASE))
    return c,stages

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='newton-window.kmx')
    p.add_argument('--receipt',default='newton-window-receipt.json')
    args=p.parse_args()
    r,trie,ints=setup();m,cwidth,_,base=classical(r,ints)
    margin=float(F(1,10*D*2048));candidates=[]
    for spec,tab in window_cases(r,ints,m,cwidth):
        c,stages=build_window(r,trie,ints,m,spec)
        raw=cost_proxy(c,c.ops,margin)
        ops,_,erased=replay_cert(c,True);c.ops=ops
        row=cost_proxy(c,ops,margin)
        print(json.dumps(dict(spec=spec,raw=raw,selected=row,erased=erased,stages=stages)),flush=True)
        candidates.append((row['score_proxy'],c,spec,tab,row,raw,stages,erased))
    _,c,spec,tab,row,raw,stages,erased=min(candidates,key=lambda x:x[0])
    certify(c,tab);save_ops(c.ops,args.out)
    receipt=dict(mode='double_window_symmetric_square',selected=row,raw=raw,stages=stages,
       spec=spec,baseline_classical=base,erased=erased,valid_inputs=N,all_basis_inputs=1<<W,
       exact_phase_equality=True,all_branches_certified=True,
       alternatives=[dict(spec=s,selected=q,raw=r0) for _,_,s,_,q,r0,_,_ in candidates],
       sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(receipt,f,indent=2)
    print(json.dumps(receipt),flush=True)
