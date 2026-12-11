"""INV-061: split low residual and shorten numerator product live ranges."""
import numerator_interval as ni
from numerator_interval import *

def fit_split_residual(spec,lo,hi):
    table,tab,info=ni.fit(*spec,lo,hi)
    B,FP,k=spec;n=np.arange(hw.V0,hw.V1,dtype=np.int64)
    q=np.sqrt(16*n).astype(np.int64);d=2*q+1;delta=64*n-d*d
    h=delta>>6;f=delta&63
    assert np.all((f&7)==7) and np.all((h>=-512)&(h<512))
    wc=np.array([v[0] for v in table.values()],dtype=np.int64)[(q>>k)-(4096>>k)]
    sl=np.array([v[1] for v in table.values()],dtype=np.int64)[(q>>k)-(4096>>k)]
    beta=np.array([v[2] for v in table.values()],dtype=np.int64)[(q>>k)-(4096>>k)]
    wc=(wc-sl*(q&((1<<k)-1)))>>FP;cut=B-GUARD
    full=-hw.keep(wc,delta&65535,cut)+(wc<<(16-cut))*(delta<0)
    low=hw.keep(wc,f,cut)
    high=-hw.keep(wc,h&1023,cut-6)+(wc<<(16-cut))*(h<0)
    assert np.array_equal(full,high-low)
    initial=beta-low
    # Use universal coefficient bound, not a sampled range.
    bound=(int(wc.max())*63)>>cut
    width=max(bound.bit_length()+1,int(beta.max()).bit_length()+1)
    assert np.all(initial>=-(1<<(width-1))) and np.all(initial<(1<<(width-1)))
    assert np.array_equal(tab[hw.V0:].astype(np.int64),((1<<39)+(((initial+high)>>GUARD)<<13))//d)
    info.update(low_width=width,low_max=int(low.max()),low_bound=bound,
                initial_min=int(initial.min()),initial_max=int(initial.max()),high_operand_bits=10,
                exact_split_points=len(n))
    return table,tab,info

def low_residual(c,ar,Q,A,T,cut,width):
    # The low residual f=(-d^2 mod64) has three constant low ones.
    assert cut>=6 and width<len(T)
    Freg=ar.take(3)
    values={b:(((-(2*b+1)**2)&63)>>3,) for b in range(16)}
    load(c,ar,Q[:4],values,(Freg,))
    Y=T[:width];pad=ar.take(width);carry=ar.take(1)[0]
    for j in range(6):
        src=A[cut-j:cut-j+width]
        if not src:continue
        X=src+pad[:width-len(src)];s=mark(c)
        if j<3:add_mod(c,X,Y,carry)
        else:dw.controlled_add(c,Freg[j-3],X,Y,carry)
        c.ops[s:]=list(reversed(since(c,s)))
    ar.free(pad,[carry])
    load(c,ar,Q[:4],values,(Freg,));ar.free(Freg)
    for y in T[width:]:c.add('CX',Y[-1],y)

def test_low():
    cases=0
    for na,cut in ((7,6),(8,7),(9,8)):
        x=np.arange(1<<(na+4),dtype=np.int64);a=x&((1<<na)-1);q=x>>na
        f=(-(2*q+1)**2)&63
        width=(((1<<na)-1)*63>>cut).bit_length()+1
        for beta in (0,2,7):
            ar=LendArena();A=ar.take(na);Q=ar.take(4);T=ar.take(width+3);c=Circuit()
            const(c,T,beta);low_residual(c,ar,Q,A,T,cut,width)
            w,mask=get_wires(c,[A,Q],[a,q]);before=w.copy()
            replay(c.ops,w,mask);check_word(w,T,beta-hw.keep(a,f,cut))
            assert all(w[j]==before[j] for j in range(len(w)) if j not in T)
            replay(reversed(c.ops),w,mask);assert w==before;cases+=len(x)
    return cases

def build_split(info,table,root_clean,div_clean,group,phase_mode,direct,release_slope):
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
    Freg=ar.take(2);nz,neg=Freg
    tab4={}
    for b in range(16):
        off=((b|1)**2+15)//16-((2*b+1)**2+63)//64
        tab4[b]=(int(off!=0),int(off<0))
    load(c,ar,Q[:4],tab4,([nz],[neg]))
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
    load(c,ar,Q[:4],tab4,([nz],[neg]));ar.free(Freg)
    # coefficient Wc via a small affine table and exact product
    coordops=since(c,ss0);s0=mark(c)
    A=ar.take(max(v[0].bit_length() for v in table.values()))
    S=ar.take(max(v[1].bit_length() for v in table.values()))
    load(c,ar,Q[k:],{row:v[:2] for row,v in table.items()},(A,S))
    fn=dw.direct_window if direct else hw.mul_window
    fn(c,ar,S,Q[:k],A,0,negative=True)
    if release_slope:
        load(c,ar,Q[k:],{row:(v[1],) for row,v in table.items()},(S,));ar.free(S)
    coeffops=since(c,s0);s0=mark(c)
    low_residual(c,ar,Q,A[FP:],T,B-GUARD,info['low_width'])
    if direct:signed_direct(c,ar,A[FP:],H,T,B-GUARD-6)
    else:hw.mul_window(c,ar,A[FP:],H,T,B-GUARD-6,negative=True,signed_b=True)
    prodops=since(c,s0);J=T[GUARD:]
    undo(c,coeffops);ar.free(A)
    if not release_slope:ar.free(S)
    undo(c,coordops)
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
    p.add_argument('--out',default='split-residual.kmx')
    p.add_argument('--receipt',default='split-residual-receipt.json')
    args=p.parse_args()
    checks=dict(low_residual_gate_states=test_low())
    print(json.dumps(checks),flush=True)
    lo,hi=fine_intervals(P);margin=float(F(1,10*D*2048));best={};n=0
    for spec in ni.SPECS:
        table,tab,info=fit_split_residual(spec,lo,hi)
        print(json.dumps(dict(classical=info)),flush=True)
        for direct in (False,True):
            for release in (False,True):
                for rc,dc in ((0,0),(4,4)):
                    for group in (0,2):
                        mode='padded' if group else 'cyclic'
                        c,stages=build_split(info,table,rc,dc,group,mode,direct,release)
                        raw=cost_proxy(c,c.ops,margin);n+=1
                        entry=dict(spec=info,direct=direct,release_slope=release,root_clean=rc,
                                   division_clean=dc,group=group,phase_mode=mode,raw=raw,stages=stages)
                        key=(direct,release,group)
                        if key not in best or raw['score_proxy']<best[key][0]:
                            best[key]=(raw['score_proxy'],c,tab,entry)
    tested=[]
    for _,c,tab,e in best.values():
        ops,_,erased=replay_cert(c,True);c.ops=ops
        row=cost_proxy(c,ops,margin);certify(c,tab)
        print(json.dumps(dict(architecture=e,selected=row,erased=erased,exact_phase=True)),flush=True)
        tested.append((row['score_proxy'],c,tab,e,row,erased))
    _,c,tab,e,row,erased=min(tested,key=lambda x:x[0])
    save_ops(c.ops,args.out)
    receipt=dict(mode='split_signed_residual',selected=row,architecture=e,
       erased=erased,tests=checks,valid_inputs=N,all_basis_inputs=1<<W,
       exact_phase_equality_on_nonzero=True,all_branches_certified=True,
       architectures_screened=n,alternatives=[dict(architecture=a,selected=q,erased=z) for _,_,_,a,q,z in tested],
       sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(receipt,f,indent=2)
    print(json.dumps(receipt),flush=True)
