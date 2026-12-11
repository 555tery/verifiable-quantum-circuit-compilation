"""INV-059: zero-feed sign-history erasure and recycled numerator.
Independent reversible construction; no upstream code or circuit imported.
"""
from root_division import *

def div_step(c,ar,Q,R,f,prev,clean):
    Y=[f]+R
    if prev is not None:
        for y in Y:c.add('CX',prev,y)
    high_add(c,ar,Q,Y[1:],Y[0],clean)
    c.add('X',Y[0])
    if prev is not None:
        for y in Y:c.add('CX',prev,y)
    nxt=Y.pop();c.add('X',nxt)
    return nxt,Y

def history_anf(g):
    M=1<<g;ans=[]
    for a in range(1<<(2*g)):
        d=2*(a&(M-1))+1;r=2*(a>>g)+1
        b=next(b for b in range(M) if (M+d*(M-1-2*b)-r)%(2*M)==0)
        ans.append(b)
    for i in range(2*g):
        for j in range(1<<(2*g)):
            if j>>i&1:ans[j]^=ans[j^(1<<i)]
    return [(m,v) for m,v in enumerate(ans) if v]

def erase_history(c,ar,Q,R,history):
    g=len(history);controls=Q[:g]+R[1:g+1];targets=history[::-1]
    assert len(set(controls+targets))==len(controls)+len(targets)==3*g
    for m,v in history_anf(g):
        qs=[q for i,q in enumerate(controls) if m>>i&1]
        ts=[q for i,q in enumerate(targets) if v>>i&1]
        if len(qs)==0:
            for t in ts:c.add('X',t)
        elif len(qs)==1:
            for t in ts:c.add('CX',qs[0],t)
        elif len(qs)==2:
            for t in ts:c.add('CCX',*qs,t)
        else:
            work=ar.take(len(qs)-2);s=mark(c)
            c.add('CCX',qs[0],qs[1],work[0])
            for i,t in enumerate(work[1:],2):c.add('CCX',work[i-2],qs[i],t)
            pre=since(c,s)
            for t in ts:c.add('CCX',work[-1],qs[-1],t)
            undo(c,pre);ar.free(work)

def digit_phase(c,ar,word,e,mode):
    if mode=='cyclic':
        sd.cyclic_phase(c,ar,word,e);return
    if mode=='padded':
        phased(c,ar,word,e);return
    assert mode=='selectors'
    flags=[W+SHIFTS.index(2*(1<<j)) for j in range(4)]
    a,b,t,u=ar.take(4)
    for exponent in range(11):
        s=mark(c)
        for j,q in enumerate(flags):
            if not exponent>>j&1:c.add('X',q)
        c.add('CCX',flags[0],flags[1],a)
        c.add('CCX',flags[2],flags[3],b)
        c.add('CCX',a,b,t)
        pre=since(c,s)
        for i,q in enumerate(word):
            c.add('CCX',t,q,u);phase_angle(c,u,1<<(i+exponent),1<<e)
            c.add('CCX',t,q,u)
        undo(c,pre)
    ar.free([a,b,t,u])

def streamed_phase(c,ar,Q,R,J,clean,group,phase_mode):
    # First 14 variable feed bits, then 13 constant zero bits.
    # Retain prefix quotient but stream old signs in the odd-residue tail.
    busy=set(ar.busy);arithmetic=[];s=mark(c)
    head,R=divider(c,ar,Q,R,J,clean)
    arithmetic.extend(since(c,s))
    digit_phase(c,ar,head,35+P-13,phase_mode)
    s=mark(c);f=ar.take(1)[0]
    prev,R=div_step(c,ar,Q,R,f,head[0],clean)
    arithmetic.extend(since(c,s))
    remaining=12
    while remaining:
        g=min(remaining,group);history=[];s=mark(c)
        for _ in range(g):
            history.append(prev);f=ar.take(1)[0]
            prev,R=div_step(c,ar,Q,R,f,prev,clean)
        arithmetic.extend(since(c,s));remaining-=g
        if remaining:
            digit_phase(c,ar,history[::-1],35+P-(remaining+1),phase_mode)
        else:
            digit_phase(c,ar,[prev]+history[::-1],35+P,phase_mode)
        s=mark(c);erase_history(c,ar,Q,R,history)
        arithmetic.extend(since(c,s));ar.free(history)
    # Inverse of arithmetic only, not phase operations.
    undo(c,arithmetic);ar.busy=busy

def test_history():
    n=0
    for g in (1,2,3,4):
        m=max(g,4);vals=[]
        for a in range(1<<m):
            d=2*a+1
            for r in range(-d,d):
                if r&1:vals.append((a,r))
        a,r=np.array(vals,dtype=np.int64).T
        ar=LendArena();Q=ar.take(m);R=ar.take(m+1);prev=ar.take(1)[0]
        c=Circuit();R0=R.copy();p0=prev;history=[]
        for j in range(g):
            history.append(prev);f=ar.take(1)[0]
            prev,R=div_step(c,ar,Q,R,f,prev,0)
        erase_history(c,ar,Q,R,history)
        w,mask=get_wires(c,[Q,R0,[p0]],[a,r,(r>=0).astype(np.int64)])
        before=w.copy();replay(c.ops,w,mask)
        v=r.copy();d=2*a+1
        for _ in range(g):v=2*v+np.where(v>=0,-d,d)
        check_word(w,R,v);check_word(w,[prev],(v>=0).astype(np.int64))
        check_word(w,Q,a);assert all(w[j]==0 for j in history)
        assert all(w[j]==0 for j in range(len(w)) if j not in Q+R+[prev])
        replay(reversed(c.ops),w,mask);assert w==before;n+=len(a)
    return n

def build_recycled(k,table,root_clean,div_clean,group,phase_mode):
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
    s=mark(c);ss0=mark(c)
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
    load(c,ar,Q[k:],table,(A,S))
    hw.mul_window(c,ar,S,Q[:k],A,0,negative=True)
    coeffops=since(c,s0);s0=mark(c)
    const(c,T,2)
    hw.mul_window(c,ar,A[FP:],f+H,T,BPREC-GUARD,negative=True,signed_b=True)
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
    undo(c,prodops);ar.free(T)
    undo(c,coeffops);undo(c,coordops)
    assert not any(q in ar.busy for q in R[:4]);ar.busy.update(R[:4])
    undo(c,rootops);ar.free(pad,[top]);undo(c,normops)
    assert ar.busy==set(range(BASE))
    return c,stages

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='stream-divider.kmx')
    p.add_argument('--receipt',default='stream-divider-receipt.json')
    args=p.parse_args()
    checks=dict(history_gate_states=test_history(),root_gate_states=test_root(),divider_gate_states=test_divider())
    print(json.dumps(checks),flush=True)
    lo,hi=fine_intervals(P);margin=float(F(1,10*D*2048));best={};n=0
    for k in (5,4):
        table,tab,info=model(k,lo,hi);print(json.dumps(dict(classical=info)),flush=True)
        for rc,dc in ((0,0),(4,4)):
            for group in (0,2,3,4):
                for mode in ('cyclic','padded','selectors') if group else ('cyclic',):
                    c,stages=build_recycled(k,table,rc,dc,group,mode)
                    raw=cost_proxy(c,c.ops,margin);n+=1
                    entry=dict(spec=info,root_clean=rc,division_clean=dc,group=group,phase_mode=mode,raw=raw,stages=stages)
                    key=(group,mode)
                    if key not in best or raw['score_proxy']<best[key][0]:
                        best[key]=(raw['score_proxy'],c,tab,entry)
    tested=[]
    for _,c,tab,e in best.values():
        ops,_,erased=replay_cert(c,True);c.ops=ops
        row=cost_proxy(c,ops,margin);print(json.dumps(dict(architecture=e,selected=row,erased=erased)),flush=True)
        tested.append((row['score_proxy'],c,tab,e,row,erased))
    _,c,tab,e,row,erased=min(tested,key=lambda x:x[0])
    certify(c,tab);save_ops(c.ops,args.out)
    receipt=dict(mode='streamed_zero_feed_division',selected=row,architecture=e,
       erased=erased,tests=checks,valid_inputs=N,all_basis_inputs=1<<W,
       exact_phase_equality_on_nonzero=True,all_branches_certified=True,
       architectures_screened=n,alternatives=[dict(architecture=a,selected=q,erased=z) for _,_,_,a,q,z in tested],
       sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(receipt,f,indent=2)
    print(json.dumps(receipt),flush=True)
