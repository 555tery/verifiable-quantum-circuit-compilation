"""INV-060: exact interval-specific numerator rounding and narrow coefficient.
No upstream code or circuit imported.
"""
from stream_divider import *
import direct_window as dw

SPECS=((16,3,4),(15,4,5),(14,4,4),(13,5,3))

def fit(B,FP,k,lo,hi):
    n=np.arange(hw.V0,hw.V1,dtype=np.int64)
    q=np.sqrt(16*n).astype(np.int64)
    assert np.all(q*q<=16*n) and np.all((q+1)**2>16*n)
    d=2*q+1;delta=64*n-d*d
    H=1<<k;c=1<<(25+B+FP);table={}
    a=np.zeros(8192//H,dtype=np.int64);s=a.copy()
    for i in range(4096//H,8192//H):
        d0=(2*i*H+1)**2;d1=(2*(i+1)*H+1)**2;den=H*d0*d1
        a[i]=(c+d0//2)//d0+(1<<(FP-1))
        s[i]=(c*(d1-d0)+den//2)//den
    wc=(a[q>>k]-s[q>>k]*(q&(H-1)))>>FP
    cut=B-GUARD
    T=-hw.keep(wc,delta&65535,cut)+(wc<<(16-cut))*(delta<0)
    jl=np.maximum(-(1<<(JW-1)),-np.floor_divide(-(lo*d-(1<<39)),1<<13))
    ju=np.minimum((1<<(JW-1))-1,((hi+1)*d-1-(1<<39))//(1<<13))
    starts=np.r_[0,np.flatnonzero(np.diff(q>>k))+1]
    lower=np.maximum.reduceat(8*jl-T,starts)
    upper=np.minimum.reduceat(8*ju+7-T,starts)
    assert np.all(lower<=upper)
    bias=np.clip(np.full_like(lower,2),lower,upper)
    assert np.all(bias>=0)
    for i,b in enumerate(bias,4096//H):table[i]=(int(a[i]),int(s[i]),int(b))
    J=(T+bias[(q>>k)-(4096>>k)])>>GUARD
    assert np.all((J>=jl)&(J<=ju))
    phase=((1<<39)+(J<<13))//d
    assert np.all((phase>=lo)&(phase<=hi))
    tab=np.zeros(1<<W,dtype=np.uint64);tab[hw.V0:]=phase.astype(np.uint64)
    worst=float(np.max(np.abs(phase/2-C/np.sqrt(n))*D*np.sqrt(n)/C))
    return table,tab,dict(B=B,FP=FP,k=k,p=P,coefficient_bits=int(wc.max()).bit_length(),
        intercept_bits=int(a.max()).bit_length(),slope_bits=int(s.max()).bit_length(),
        bias_min=int(bias.min()),bias_max=int(bias.max()),minspan=int((upper-lower).min()),
        correction_min=int(J.min()),correction_max=int(J.max()),worst_ratio=worst,
        normalized_points=len(n),exact_integer_intervals=True)

def signed_direct(c,ar,A,Z,Y,cut):
    # -K(A, signed Z) = -K(A,Z_without_sign)+sign*A*2^(m-1-cut).
    assert 0<=cut<len(Z)
    dw.direct_window(c,ar,A,Z[:-1],Y,cut,negative=True)
    off=len(Z)-1-cut
    if off<len(Y):
        target=Y[off:];src=A[:len(target)]
        pad=ar.take(len(target)-len(src));carry=ar.take(1)
        dw.controlled_add(c,Z[-1],src+pad,target,carry[0])
        ar.free(pad,carry)

def test_signed_direct():
    cases=0
    for na,nz,ny in ((3,4,5),(4,3,5),(2,5,4)):
        x=np.arange(1<<(na+nz+ny),dtype=np.int64)
        a=x&((1<<na)-1);b=(x>>na)&((1<<nz)-1);y=x>>(na+nz)
        for cut in range(nz):
            ar=LendArena();A=ar.take(na);Z=ar.take(nz);Y=ar.take(ny)
            c=Circuit();signed_direct(c,ar,A,Z,Y,cut)
            w,mask=get_wires(c,[A,Z,Y],[a,b,y]);before=w.copy()
            replay(c.ops,w,mask)
            val=y-hw.keep(a,b,cut)+(a<<(nz-cut))*(b>>(nz-1))
            check_word(w,Y,val)
            assert all(w[j]==before[j] for j in range(len(w)) if j not in Y)
            replay(reversed(c.ops),w,mask);assert w==before
            cases+=len(x)
    return cases

def build_fit(info,table,root_clean,div_clean,group,phase_mode,direct):
    k,B,FP=map(info.get,('k','B','FP'))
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
    T=ar.take(JW+GUARD)
    s=mark(c);s0=mark(c)
    load(c,ar,Q[k:],{row:(v[2],) for row,v in table.items()},(T,))
    biasops=since(c,s0);ss0=mark(c)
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
    coordops=since(c,ss0);s0=mark(c)
    A=ar.take(max(v[0].bit_length() for v in table.values()))
    S=ar.take(max(v[1].bit_length() for v in table.values()))
    load(c,ar,Q[k:],{row:v[:2] for row,v in table.items()},(A,S))
    fn=dw.direct_window if direct else hw.mul_window
    fn(c,ar,S,Q[:k],A,0,negative=True)
    coeffops=since(c,s0);s0=mark(c)
    if direct:signed_direct(c,ar,A[FP:],f+H,T,B-GUARD)
    else:hw.mul_window(c,ar,A[FP:],f+H,T,B-GUARD,negative=True,signed_b=True)
    prodops=since(c,s0);J=T[GUARD:]
    undo(c,coeffops);ar.free(A,S)
    undo(c,coordops);ar.free(Freg)
    stage('numerator_correction',s)
    # 2N = (4096-sign(J))*2^27 + (J mod 2^14)*2^13.
    # Prefix is <d for all normalized nonzero n. Quotient prefix is zero.
    s=mark(c);Rem=ar.take(14);carry=ar.take(1)
    const(c,Rem,4095);s0=mark(c)
    add_mod(c,[J[-1]]+Q,Rem,carry[0]);c.ops[s0:]=list(reversed(since(c,s0)))
    init=since(c,s);ar.free(carry)
    if group:
        streamed_phase(c,ar,Q,Rem,J,div_clean,group,phase_mode)
        stage('streamed_division_and_phase',s)
    else:
        zeros=ar.take(13);s0=mark(c)
        quotient,_=divider(c,ar,Q,Rem,zeros+J,div_clean)
        divops=since(c,s0);stage('divider',s)
        s=mark(c);sd.cyclic_phase(c,ar,quotient,35+P);stage('phase',s)
        undo(c,divops);ar.free(zeros)
    undo(c,init);ar.free(Rem)
    # No extra J copy, no second forward product just to clear it.
    c.ops.extend(coordops);c.ops.extend(coeffops)
    undo(c,prodops)
    undo(c,coeffops);undo(c,coordops);undo(c,biasops);ar.free(T)
    assert not any(q in ar.busy for q in R[:4]);ar.busy.update(R[:4])
    undo(c,rootops);ar.free(pad,[top]);undo(c,normops)
    assert ar.busy==set(range(BASE))
    return c,stages

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='numerator-interval.kmx')
    p.add_argument('--receipt',default='numerator-interval-receipt.json')
    args=p.parse_args()
    checks=dict(signed_direct_states=test_signed_direct())
    print(json.dumps(checks),flush=True)
    lo,hi=fine_intervals(P);margin=float(F(1,10*D*2048));candidates=[]
    for spec in SPECS:
        table,tab,info=fit(*spec,lo,hi)
        print(json.dumps(dict(classical=info)),flush=True)
        for direct in (False,True):
            for rc,dc in ((0,0),(4,4)):
                for group in (0,2):
                    mode='padded' if group else 'cyclic'
                    c,stages=build_fit(info,table,rc,dc,group,mode,direct)
                    raw=cost_proxy(c,c.ops,margin)
                    entry=dict(spec=info,direct=direct,root_clean=rc,division_clean=dc,
                               group=group,phase_mode=mode,raw=raw,stages=stages)
                    candidates.append((raw['score_proxy'],c,tab,entry))
    short=[]
    for direct in (False,True):
        for group in (0,2):
            short.append(min((t for t in candidates if t[3]['direct']==direct and t[3]['group']==group),key=lambda t:t[0]))
    tested=[]
    for _,c,tab,e in short:
        ops,_,erased=replay_cert(c,True);c.ops=ops
        row=cost_proxy(c,ops,margin)
        certify(c,tab)
        print(json.dumps(dict(architecture=e,selected=row,erased=erased,exact_phase=True)),flush=True)
        tested.append((row['score_proxy'],c,tab,e,row,erased))
    _,c,tab,e,row,erased=min(tested,key=lambda x:x[0])
    save_ops(c.ops,args.out)
    receipt=dict(mode='interval_numerator_refit',selected=row,architecture=e,
       erased=erased,tests=checks,valid_inputs=N,all_basis_inputs=1<<W,
       exact_phase_equality_on_nonzero=True,all_branches_certified=True,
       architectures_screened=len(candidates),
       alternatives=[dict(architecture=a,selected=q,erased=z) for _,_,_,a,q,z in tested],
       sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(receipt,f,indent=2)
    print(json.dumps(receipt),flush=True)
