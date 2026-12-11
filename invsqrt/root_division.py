"""INV-058: compact non-restoring root coordinates and reciprocal division baseline.

New original gate construction, inspired by the documented Syed root-coordinate
architecture. No upstream circuit or code is imported.
"""
from split_slope import *
import horner_window as hw
import streamed_digits as sd
from collections import Counter

class LendArena(Arena):
    def take(self,n):
        out=[]
        for _ in range(n):
            q=next(i for i in range(1000) if i not in self.busy)
            self.busy.add(q);out.append(q)
        return out

def clean_maj(c,a,b,t,z,invert=False):
    s=mark(c)
    c.add('CX',a,z);c.add('CX',a,b);c.add('CX',a,t)
    if invert:c.add('X',t)
    c.add('CCX',b,t,z)
    if invert:c.add('X',t)
    c.add('CX',a,t);c.add('CX',a,b)
    return since(c,s)

def high_add(c,ar,A,Y,cin,clean):
    """Y += A + cin (mod 2^(len(A)+1)), with implicit high zero.
    Mixed borrowed and clean carries. All source and carry wires restored.
    """
    k=len(A);assert len(Y)==k+1 and k
    n=min(clean,k);work=ar.take(n);stages=[];t=cin
    for j,(a,b) in enumerate(zip(A,Y)):
        s=mark(c)
        if j<k-n:
            maj(c,a,b,t);nxt=a
        else:
            nxt=work[j-(k-n)];clean_maj(c,a,b,t,nxt)
        stages.append((a,b,t,since(c,s)));t=nxt
    c.add('CX',t,Y[-1])
    for a,b,t,ops in reversed(stages):
        undo(c,ops);c.add('CX',a,b);c.add('CX',t,b)
    ar.free(work)

def root(c,ar,X,top,clean):
    """X is even-length little endian unsigned word, top initially zero.
    Returns floor(sqrt(X)) and low bits of nonrestoring signed remainder.
    Its omitted sign is NOT q[0]. The transformation is a permutation
    on the supplied data and top bit, with clean work.
    """
    assert len(X)%2==0
    m=len(X)//2;R=[top];Q=[];c2=ar.take(1)[0]
    for k in range(m):
        i=2*(m-k-1);Y=X[i:i+2]+R
        if not Q:
            for y in Y:c.add('X',y)
            c.add('CCX',Y[0],Y[1],Y[2]);c.add('CX',Y[0],Y[1]);c.add('X',Y[0])
            for y in Y:c.add('X',y)
        else:
            b=Q[0]
            for y in Y:c.add('CX',b,y)
            pre=clean_maj(c,Y[0],Y[1],b,c2,True)
            high_add(c,ar,Q,Y[2:],c2,clean)
            undo(c,pre)
            c.add('CX',Y[0],Y[1]);c.add('CX',b,Y[1]);c.add('X',Y[1]);c.add('X',Y[0])
            for y in Y:c.add('CX',b,y)
        digit=Y.pop();c.add('X',digit);Q.insert(0,digit);R=Y
    ar.free([c2]);return Q,R

def compress_root(c,Q,R):
    assert len(Q)==13 and len(R)==14
    # Raw R = 16n-(q OR 1)^2, whose low nibble is 15 or 7.
    for y in R[:4]:c.add('X',y)
    c.add('CX',Q[1],R[3]);c.add('CX',Q[2],R[3])

def divider(c,ar,Q,R,feed,clean):
    """Divide a prefix followed by feed bits, odd divisor d=2*q+1.
    Initial low remainder R=prefix-d modulo 2^len(R), prefix<d.
    Output quotient bits replace consumed words; source Q preserved.
    """
    assert len(R)==len(Q)+1
    out=[];prev=None
    for f in reversed(feed):
        Y=[f]+R
        if prev is not None:
            for y in Y:c.add('CX',prev,y)
        high_add(c,ar,Q,Y[1:],Y[0],clean)
        c.add('X',Y[0])
        if prev is not None:
            for y in Y:c.add('CX',prev,y)
        prev=Y.pop();c.add('X',prev);out.insert(0,prev);R=Y
    return out,R

def get_wires(c,regs,vals):
    n=len(vals[0]);w=[0]*c.summary()['qubits']
    for reg,v in zip(regs,vals):
        for i,q in enumerate(reg):w[q]=pack((v>>i)&1)
    return w,(1<<n)-1

def check_word(w,reg,v):
    assert all(w[q]==pack((v>>i)&1) for i,q in enumerate(reg))

def test_root():
    cases=0
    for m in range(1,7):
        x=np.arange(1<<(2*m),dtype=np.int64);q=np.sqrt(x).astype(np.int64)
        assert np.all(q*q<=x) and np.all((q+1)**2>x)
        r=x-(q|1)**2
        for clean in (0,1,2,4):
            ar=LendArena();X=ar.take(2*m);top=ar.take(1)[0];c=Circuit()
            Q,R=root(c,ar,X,top,clean)
            w,mask=get_wires(c,[X],[x]);before=w.copy()
            replay(c.ops,w,mask);check_word(w,Q,q);check_word(w,R,r)
            assert all(w[j]==0 for j in range(len(w)) if j not in Q+R)
            replay(reversed(c.ops),w,mask);assert w==before;cases+=len(x)
    return cases

def test_divider():
    cases=0
    for m in range(1,6):
        vals=np.array([(a,p,f) for a in range(1<<m) for p in range(2*a+1) for f in range(16)],dtype=np.int64).T
        a,p,f=vals;d=2*a+1
        for clean in (0,2):
            ar=LendArena();Q=ar.take(m);R=ar.take(m+1);Freg=ar.take(4);c=Circuit()
            out,Rend=divider(c,ar,Q,R,Freg,clean)
            w,mask=get_wires(c,[Q,R,Freg],[a,p-d,f]);before=w.copy()
            replay(c.ops,w,mask);check_word(w,out,(16*p+f)//d);check_word(w,Q,a)
            assert all(w[j]==0 for j in range(len(w)) if j not in Q+out+Rend)
            replay(reversed(c.ops),w,mask);assert w==before;cases+=len(a)
    return cases

def root_profile(clean):
    n=np.arange(1<<W,dtype=np.int64);q=np.sqrt(16*n).astype(np.int64)
    assert np.all(q*q<=16*n) and np.all((q+1)**2>16*n)
    r=16*n-(q|1)**2
    ar=LendArena();pad=ar.take(4);top=ar.take(1)[0];c=Circuit()
    Q,R=root(c,ar,pad+list(range(W)),top,clean);compress_root(c,Q,R)
    w,mask=get_wires(c,[list(range(W))],[n]);before=w.copy()
    replay(c.ops,w,mask);check_word(w,Q,q);check_word(w,R[4:],r>>4)
    assert all(w[j]==0 for j in range(len(w)) if j not in Q+R[4:])
    forward=since(c,0);replay(reversed(forward),w,mask);assert w==before
    undo(c,forward);ops,_,erased=replay_cert(c,True)
    return dict(clean=clean,Q=c.summary()['qubits'],
        forward_raw_CCX=sum(o[0]=='CCX' for o in forward),
        roundtrip_CCX=sum(o[0]=='CCX' for o in ops),
        roundtrip_erased=erased,verified_basis_inputs=len(n))

def load(c,ar,address,table,regs):
    flags=ar.take(len(address));controls=address[::-1];n=len(address)
    nodes={(j,a>>(n-j)) for a in table for j in range(n+1)}
    def go(j,a):
        if j==n:
            for reg,v in zip(regs,table[a]):
                assert 0<=v<(1<<len(reg))
                for i,q in enumerate(reg):
                    if v>>i&1:c.add('CX',flags[-1],q)
            return
        f=flags[j];q=controls[j]
        op=('CX',q,f) if j==0 else ('CCX',flags[j-1],q,f)
        toggle=('X',f) if j==0 else ('CX',flags[j-1],f)
        c.add(*op)
        if (j+1,2*a+1) in nodes:go(j+1,2*a+1)
        if (j+1,2*a) in nodes:
            c.add(*toggle);go(j+1,2*a);c.add(*toggle)
        c.add(*op)
    go(0,0);ar.free(flags)

# Model: centered root q, d=2q+1, delta=64n-d^2.
# N=2^38+2^12 J, J=rounded signed truncated product of delta and
# piecewise affine reciprocal-square coefficient Wc, p=1 floor division.
BPREC=16;FP=5;GSHIFT=12;GUARD=3;JW=14;P=1

def tables(k):
    H=1<<k;c=1<<(37-GSHIFT+BPREC+FP);out={}
    for i in range(4096//H,8192//H):
        d0=(2*i*H+1)**2;d1=(2*(i+1)*H+1)**2;den=H*d0*d1
        out[i]=((c+d0//2)//d0+(1<<(FP-1)),(c*(d1-d0)+den//2)//den)
    return out

def model(k,lo,hi):
    n=np.arange(hw.V0,hw.V1,dtype=np.int64);q=np.sqrt(16*n).astype(np.int64)
    assert np.all(q*q<=16*n) and np.all((q+1)**2>16*n)
    d=2*q+1;raw=16*n-(q|1)**2;h=n-((d*d+63)//64)
    b=q&15
    off=((b|1)**2+15)//16-((2*b+1)**2+63)//64
    assert np.array_equal(h,(raw>>4)+(1-2*(q&1))*(q>>4)+off)
    assert np.all((h>=-512)&(h<=511))
    delta=64*n-d*d;assert np.array_equal(delta,64*h+((-d*d)&63))
    table=tables(k);a0=np.zeros(1<<(13-k),dtype=np.int64);s0=a0.copy()
    for a,(av,sv) in table.items():a0[a]=av;s0[a]=sv
    wc=(a0[q>>k]-s0[q>>k]*(q&((1<<k)-1)))>>FP
    cut=BPREC-GUARD
    T=-hw.keep(wc,delta&65535,cut)+(wc<<(16-cut))*(delta<0)
    J=(T+(1<<(GUARD-1)))>>GUARD
    assert np.all((J>=-(1<<(JW-1)))&(J<(1<<(JW-1))))
    num=(1<<38)+(J<<GSHIFT)
    phase=(num<<P)//d
    assert np.all((phase>=lo)&(phase<=hi))
    tab=np.zeros(1<<W,dtype=np.uint64);tab[hw.V0:]=phase.astype(np.uint64)
    worst=float(np.max(np.abs(phase/(1<<P)-C/np.sqrt(n))*D*np.sqrt(n)/C))
    return table,tab,dict(k=k,p=P,coefficient_bits=int(wc.max()).bit_length(),
       correction_bits=JW,correction_min=int(J.min()),correction_max=int(J.max()),
       worst_ratio=worst,normalized_points=len(n),exact_integer_intervals=True)

def build(k,table,root_clean,div_clean):
    c=Circuit();ar=LendArena();stages={}
    def stage(name,s):
        ops=since(c,s);stages[name]=dict(CCX=sum(o[0]=='CCX' for o in ops),
                        peak=c.summary()['qubits'],ops=len(ops))
    s=mark(c)
    for op in Normalizer(0).build().ops:c.add(*op)
    normops=since(c,s);stage('normalize',s)
    s=mark(c);pad=ar.take(4);top=ar.take(1)[0]
    Q,R=root(c,ar,pad+list(range(W)),top,root_clean);compress_root(c,Q,R)
    rootops=since(c,s);H=R[4:];ar.free(R[:4]);stage('root',s)
    # Calculate J out-of-place once, then release all interpolation work.
    J=ar.take(JW);s=mark(c);ss0=mark(c)
    Freg=ar.take(8);f=Freg[:6];nz,neg=Freg[6:]
    tab4={}
    for b in range(16):
        off=((b|1)**2+15)//16-((2*b+1)**2+63)//64
        tab4[b]=((-(2*b+1)**2)&63,int(off!=0),int(off<0))
    load(c,ar,Q[:4],tab4,(f,[nz],[neg]))
    z=ar.take(1);carry=ar.take(1)
    for y in H:c.add('CX',Q[0],y)
    add_mod(c,Q[4:]+z,H,carry[0])
    for y in H:c.add('CX',Q[0],y)
    ar.free(z)
    zz=ar.take(9)
    for y in H:c.add('CX',neg,y)
    add_mod(c,[nz]+zz,H,carry[0])
    for y in H:c.add('CX',neg,y)
    ar.free(zz,carry)
    # coefficient Wc via a small affine table and exact product
    A=ar.take(max(v[0].bit_length() for v in table.values()))
    S=ar.take(max(v[1].bit_length() for v in table.values()))
    load(c,ar,Q[k:],table,(A,S))
    hw.mul_window(c,ar,S,Q[:k],A,0,negative=True)
    T=ar.take(JW+GUARD);const(c,T,1<<(GUARD-1))
    hw.mul_window(c,ar,A[FP:],f+H,T,BPREC-GUARD,negative=True,signed_b=True)
    prep=since(c,ss0);copy(c,T[GUARD:],J);undo(c,prep)
    ar.free(T,A,S,Freg);jops=since(c,s);stage('numerator_correction',s)
    # 2N = (4096-sign(J))*2^27 + (J mod 2^14)*2^13.
    # Prefix is <d for all normalized nonzero n. Quotient prefix is zero.
    s=mark(c);Rem=ar.take(14);carry=ar.take(1)
    const(c,Rem,4095);s0=mark(c)
    add_mod(c,[J[-1]]+Q,Rem,carry[0]);c.ops[s0:]=list(reversed(since(c,s0)))
    init=since(c,s);ar.free(carry)
    zeros=ar.take(13);s0=mark(c)
    quotient,_=divider(c,ar,Q,Rem,zeros+J,div_clean)
    divops=since(c,s0);stage('divider',s)
    s=mark(c);sd.cyclic_phase(c,ar,quotient,35+P);stage('phase',s)
    undo(c,divops);ar.free(zeros);undo(c,init);ar.free(Rem)
    undo(c,jops);ar.free(J)
    assert not any(q in ar.busy for q in R[:4]);ar.busy.update(R[:4])
    undo(c,rootops);ar.free(pad,[top]);undo(c,normops)
    assert ar.busy==set(range(BASE))
    return c,stages

def certify(c,tab):
    v=np.arange(1<<W,dtype=np.uint32);s=np.zeros_like(v)
    for amount in SHIFTS:
        flag=(v>>(W-amount))==0
        v=np.where(flag,v<<amount,v);s+=flag.astype(np.uint32)*(amount//2)
    expect=np.left_shift(tab[v],s.astype(np.uint64))<<np.uint64(64-35-P)
    planes=[0]*64;exact_phase(c,planes,1)
    # x=0 is outside the task; its arithmetic is still reversible.
    mask=((1<<(1<<W))-1)^1
    assert all(((x^pack((expect>>i)&1))&mask)==0 for i,x in enumerate(planes))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='root-division.kmx')
    p.add_argument('--receipt',default='root-division-receipt.json')
    args=p.parse_args()
    checks=dict(root_gate_states=test_root(),divider_gate_states=test_divider())
    profiles=[root_profile(i) for i in (0,2,4,8)]
    print(json.dumps(dict(tests=checks,root_profiles=profiles)),flush=True)
    lo,hi=fine_intervals(P);margin=float(F(1,10*D*2048));candidates=[]
    for k in (5,4):
        table,tab,info=model(k,lo,hi);print(json.dumps(dict(classical=info)),flush=True)
        for rc,dc in ((0,0),(4,0),(4,4),(8,4)):
            c,stages=build(k,table,rc,dc)
            raw=cost_proxy(c,c.ops,margin)
            entry=dict(spec=info,root_clean=rc,division_clean=dc,raw=raw,stages=stages)
            candidates.append((raw['score_proxy'],c,tab,entry))
    # Evaluate best raw per divider carry strategy, plus root-only variants.
    short=[]
    for rc,dc in ((0,0),(4,0),(4,4),(8,4)):
        short.append(min((t for t in candidates if t[3]['root_clean']==rc and t[3]['division_clean']==dc),key=lambda t:t[0]))
    tested=[]
    for _,c,tab,e in short:
        ops,_,erased=replay_cert(c,True);c.ops=ops
        row=cost_proxy(c,ops,margin);print(json.dumps(dict(architecture=e,selected=row,erased=erased)),flush=True)
        tested.append((row['score_proxy'],c,tab,e,row,erased))
    _,c,tab,e,row,erased=min(tested,key=lambda x:x[0])
    certify(c,tab);save_ops(c.ops,args.out)
    receipt=dict(mode='nonrestoring_root_division_reference',selected=row,architecture=e,
       erased=erased,tests=checks,root_profiles=profiles,valid_inputs=N,
       all_basis_inputs=1<<W,exact_phase_equality_on_nonzero=True,
       all_branches_certified=True,architectures_screened=len(candidates),
       alternatives=[dict(architecture=a,selected=q,erased=z) for _,_,_,a,q,z in tested],
       sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(receipt,f,indent=2)
    print(json.dumps(receipt),flush=True)
