"""INV-040: end-to-end reversible Newton reference, with signed modular residual.
All input bits restored. No data-dependent classical branch. Exact bitplane
certificate and pinned official verifier, not just classical approximation.
"""
from arithmetic_phase import *
from phase_compression import exact_phase,cost_proxy
from newton_seed_partition import partition as seed_partition
from collections import Counter

BSEED=15
K=3*BSEED-4
G=1<<25
UNIT=1<<(25-BSEED)
C=1<<35

def nr(c,v):
    a=isqrt(c*c//v)
    return a+int((2*a+1)**2*v<=4*c*c)
def rd(a,b):return (a+b//2)//b

def setup():
    leaves=seed_partition(BSEED)
    r=max(h.bit_length()-1 for a,h,_,_ in leaves)
    trie={};ints=[]
    for a,h,_,_ in leaves:
        m=h.bit_length()-1
        Y0=nr(1<<(BSEED+18),a);Y1=nr(1<<(BSEED+18),a+h)
        bias=rd(3*h*h*(Y0+1),64*a*a)
        slope=(Y0-Y1)<<(r-m)
        intercept=((Y0-bias)<<r)+slope*(a&((1<<r)-1))+(1<<(r+7))
        trie[(W-m,a>>m)]=(intercept,slope)
        ints.append((a,h,intercept,slope))
    return r,trie,ints

def classical(r,ints):
    v=np.arange(1<<20,1<<22,dtype=np.int64)
    a=np.empty_like(v)
    for start,h,I,S in ints:
        z=v[start-(1<<20):start+h-(1<<20)]&((1<<r)-1)
        a[start-(1<<20):start+h-(1<<20)]=(I-S*z)>>(r+8)
    assert np.all(a>0) and np.all(a<=1<<BSEED)
    R0=(1<<(2*BSEED+20))-v*a*a
    maxabs=int(np.max(np.abs(R0)))
    m=max(1,maxabs.bit_length()+1)
    prod=a*R0
    corr=(prod+(1<<(K-1)))>>K
    cwidth=max(2,int(np.max(np.abs(corr))).bit_length()+1)
    # Exact signed product rounding is correctly represented modulo 2^(K+cwidth).
    assert np.all(prod+(1<<(K-1))>=-(1<<(K+cwidth-1)))
    assert np.all(prod+(1<<(K-1))<(1<<(K+cwidth-1)))
    q=a*UNIT+corr
    assert np.all(q>=0) and np.all(q<=G)
    assert np.all(q[1:]<q[:-1])
    # Exact normalized tolerance check: squared inequalities, no floating acceptance.
    l=(C*(10*D-9))**2;h=(C*(10*D+9))**2;dd=(10*D)**2
    for V,Q in zip(v.tolist(),q.tolist()):
        assert l<=Q*Q*V*dd<=h,(V,Q)
    ratio=np.abs(q.astype(float)-C/np.sqrt(v))*D*np.sqrt(v)/C
    tab=np.zeros(1<<W,dtype=np.uint64);tab[1<<20:]=q.astype(np.uint64)
    return m,cwidth,tab,dict(seed_rows=len(ints),residual_bits=m,
        correction_bits=cwidth,largest_abs_residual=maxabs,
        largest_abs_correction=int(np.max(np.abs(corr))),
        normalized_points=len(v),worst_ratio=float(np.max(ratio)),
        all_integer_tolerance_checks=True)

class Arena:
    def __init__(self):self.busy=set(range(BASE))
    def take(self,n):
        out=[]
        for _ in range(n):
            q=next(i for i in range(BASE,1000) if i not in self.busy)
            self.busy.add(q);out.append(q)
        return out
    def free(self,*regs):
        for reg in regs:
            for q in reg:self.busy.remove(q)

def undo(c,ops):c.ops.extend(reversed(ops))
def mark(c):return len(c.ops)
def since(c,start):return c.ops[start:]
def const(c,A,x):
    for i,q in enumerate(A):
        if x>>i&1:c.add('X',q)
def copy(c,A,B):
    for a,b in zip(A,B):c.add('CX',a,b)

def lookup(c,trie,A,B,flags):
    nodes=set(trie)
    for d,p in trie:
        for i in range(d):nodes.add((i,p>>(d-i)))
    def visit(d,p):
        if (d,p) in trie:
            for reg,v in zip((A,B),trie[d,p]):
                for i,q in enumerate(reg):
                    if v>>i&1:c.add('CX',flags[d-1],q)
            return
        assert (d,p) in nodes
        q=W-1-d;t=flags[d]
        op=('CX',q,t) if d==0 else ('CCX',flags[d-1],q,t)
        toggle=('X',t) if d==0 else ('CX',flags[d-1],t)
        c.add(*op)
        if (d+1,2*p+1) in nodes:visit(d+1,2*p+1)
        if (d+1,2*p) in nodes:
            c.add(*toggle);visit(d+1,2*p);c.add(*toggle)
        c.add(*op)
    visit(0,0)

def mul_acc(c,ar,A,B,Y,negative=False,signed_b=False):
    """Y +=/-= A*B mod 2^len(Y), preserving A,B, temp clean."""
    T=ar.take(len(Y));carry=ar.take(1)[0]
    for i,a in enumerate(A[:len(Y)]):
        n=len(Y)-i;start=mark(c)
        for j,b in enumerate(B[:n]):
            if a==b:c.add('CX',a,T[j])
            else:c.add('CCX',a,b,T[j])
        if signed_b and n>len(B):
            for j in range(len(B),n):c.add('CX',T[len(B)-1],T[j])
        prep=since(c,start)
        start=mark(c);add_mod(c,T[:n],Y[i:],carry)
        if negative:
            ops=since(c,start);c.ops[start:]=list(reversed(ops))
        undo(c,prep)
    ar.free(T,[carry])

def phase_word(c,ar,Q):
    # Standard cyclic left rotation with a clean padded word, using the
    # existing normalizer's exponent flags; 26-bit q includes q=2^25.
    pad=ar.take(10);A=Q+pad
    start=mark(c);shift(c,A);ops=since(c,start)
    for i,q in enumerate(A):
        phase_angle(c,q,1<<i,1<<35)
    undo(c,ops);ar.free(pad)

def build(r,trie,ints,m,cwidth,mode):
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
    assert r+8+len(S)<=len(A)
    copy(c,A[r+8:r+8+len(S)],S)
    undo(c,seedprep);ar.free(A,B,flags)
    seedops=since(c,start);stage('seed_compute',start)
    # Square is reused for the modular Va^2; its register is cleaned before
    # multiplying the signed residual by the seed.
    start=mark(c);R0=ar.take(m);A2=ar.take(min(m,2*len(S)))
    sqstart=mark(c);mul_acc(c,ar,S,S,A2);sq=since(c,sqstart)
    const(c,R0,1<<(2*BSEED+20))
    # A2 is unsigned even when its high bits have been truncated.
    mul_acc(c,ar,list(range(W)),A2,R0,negative=True)
    undo(c,sq);ar.free(A2)
    resops=since(c,start);stage('residual_compute',start)
    start=mark(c);P=ar.take(K+cwidth)
    const(c,P,1<<(K-1));mul_acc(c,ar,S,R0,P,signed_b=True)
    prodops=since(c,start);stage('correction_compute',start)
    start=mark(c)
    if mode=='fused':
        # Build the 26-bit integer q, not separate seed and residual phases.
        Q=ar.take(26);T=ar.take(26);carry=ar.take(1)
        Cbits=P[K:]
        for j,q in enumerate(Q):c.add('CX',Cbits[min(j,len(Cbits)-1)],q)
        copy(c,S,T[25-BSEED:])
        add_mod(c,T,Q,carry[0]);copy(c,S,T[25-BSEED:])
        qops=since(c,start);ar.free(T,carry)
        stage('output_integer',start)
        start=mark(c);phase_word(c,ar,Q);stage('phase',start)
        # qops uses T and carry; they are clean again after phase_word.
        undo(c,qops);ar.free(Q)
    else:raise ValueError(mode)
    undo(c,prodops);ar.free(P)
    undo(c,resops);ar.free(R0)
    undo(c,seedops);ar.free(S)
    undo(c,normops);assert ar.busy==set(range(BASE))
    return c,stages

def certify(c,tab):
    v=np.arange(1<<W,dtype=np.uint32);s=np.zeros_like(v)
    for amount in SHIFTS:
        flag=(v>>(W-amount))==0
        v=np.where(flag,v<<amount,v)
        s+=flag.astype(np.uint32)*(amount//2)
    expect=np.left_shift(tab[v],s.astype(np.uint64))<<np.uint64(64-35)
    planes=[0]*64;exact_phase(c,planes,1)
    assert all(p==pack((expect>>i)&1) for i,p in enumerate(planes))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='newton-reference.kmx')
    p.add_argument('--receipt',default='newton-reference-receipt.json')
    args=p.parse_args()
    r,trie,ints=setup();m,cwidth,tab,stats=classical(r,ints)
    print(json.dumps(dict(classical=stats)),flush=True)
    c,stages=build(r,trie,ints,m,cwidth,'fused')
    margin=float(F(1,10*D*2048))
    row=cost_proxy(c,c.ops,margin)
    print(json.dumps(dict(raw=row,stages=stages)),flush=True)
    certify(c,tab)
    c.save(args.out)
    receipt=dict(mode='fused_exact_modular_newton',selected=row,stages=stages,
        classical=stats,valid_inputs=N,all_basis_inputs=1<<W,
        exact_phase_equality=True,all_branches_certified=True,
        sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(receipt,f,indent=2)
    print(json.dumps(receipt),flush=True)
