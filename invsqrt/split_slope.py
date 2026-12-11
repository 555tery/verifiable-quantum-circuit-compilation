"""INV-045: split the varying Horner slope, exact fine-grid phase fit."""
import horner_window as hw
import direct_window as dw
from horner_window import *

SPECS=((6,5,2,3,15),(6,5,2,3,16),(7,5,2,3,13),(7,5,2,3,14),
       (8,5,2,3,11),(8,5,2,3,12),(8,5,3,4,11))

def fine_intervals(p):
    l=(C*(10*D-9)*(1<<p))**2;h=(C*(10*D+9)*(1<<p))**2;dd=(10*D)**2
    def lower(x):
        d=dd*x;q=isqrt(l//d);return q+int(q*q*d<l)
    return (np.fromiter((lower(x) for x in range(hw.V0,hw.V1)),dtype=np.int64,count=hw.V1-hw.V0),
            np.fromiter((isqrt(h//(dd*x)) for x in range(hw.V0,hw.V1)),dtype=np.int64,count=hw.V1-hw.V0))

def keep_ext(a,z,cut):
    if cut<0:return (a*z)<<(-cut)
    return hw.keep(a,z,cut)

def fit_split(k,p,d1,d2,t,lo,hi):
    r=20-k;z=np.arange(1<<r,dtype=np.int64);widths=[0]*4
    m0=m1=0;worst=0;span=1<<60;table={}
    tab=np.zeros(1<<W,dtype=np.uint64)
    for row in range(1<<k,4<<k):
        a,b,c=hw.coeff(k,row,p);b=(b+(1<<d1)//2)>>d1;c=(c+(1<<d2)//2)>>d2
        cut1=r+d1-d2;cut2=r-d1
        P=hw.keep(c,z,cut1);om=c*z-(P<<cut1)
        bias=(int(om.min())+int(om.max())+(1<<cut1))//(2<<cut1)
        B=b-bias;J=(B>>t)-1;B0=B-(J<<t)
        if J<0 or int(P.max())>B0:return None
        H=B0-P;L0=hw.keep(H,z,cut2);L1=keep_ext(J,z,cut2-t);L=L0+L1
        start=(row<<r)-hw.V0;l=lo[start:start+len(z)];u=hi[start:start+len(z)]
        mn=int(np.max(l+L));mx=int(np.min(u+L))
        if mn>mx:return None
        A=min(mx,max(mn,a));q=A-L
        assert np.all(q>=l) and np.all(q<=u)
        assert np.all(q>=0)
        table[row]=(A,B0,c,J);span=min(span,mx-mn)
        widths=[max(w,v.bit_length()) for w,v in zip(widths,table[row])]
        m0=max(m0,int(L0.max()).bit_length());m1=max(m1,int(L1.max()).bit_length())
        V=(row<<r)+z
        worst=max(worst,float(np.max(np.abs(q/(1<<p)-C/np.sqrt(V))*D*np.sqrt(V)/C)))
        tab[row<<r:(row+1)<<r]=q.astype(np.uint64)
    return table,tab,dict(k=k,p=p,d1=d1,d2=d2,t=t,r=r,widths=widths,
             low_window=m0,high_window=m1,minspan=span,worst_ratio=worst,
             normalized_points=hw.V1-hw.V0,exact_integer_intervals=True)

def mul_ext(c,ar,fn,A,B,Y,cut,negative=False):
    if cut<0:
        if -cut<len(Y):fn(c,ar,A,B,Y[-cut:],0,negative=negative)
    else:fn(c,ar,A,B,Y,cut,negative=negative)

def phased(c,ar,A,exponent,sign=1):
    pad=ar.take(10);reg=A+pad
    start=mark(c);shift(c,reg);ops=since(c,start)
    for j,q in enumerate(reg):phase_angle(c,q,sign*(1<<j),1<<exponent)
    undo(c,ops);ar.free(pad)

def build_split(table,info,fn,mode):
    c=Circuit();ar=Arena();stages={}
    k,p,d1,d2,t,r=map(info.get,('k','p','d1','d2','t','r'))
    wA,wB,wC,wJ=info['widths'];m0,m1=info['low_window'],info['high_window']
    Z=list(range(r));e=35+p
    def stage(name,start):
        ops=since(c,start);stages[name]=dict(CCX=sum(o[0]=='CCX' for o in ops),
                         operations=len(ops),peak=c.summary()['qubits'])
    start=mark(c)
    for op in Normalizer(0).build().ops:c.add(*op)
    normops=since(c,start);stage('normalize',start)
    start=mark(c);H=ar.take(wB);C2=ar.take(wC)
    hw.load_words(c,ar,k,{row:(v[1],v[2]) for row,v in table.items()},(H,C2))
    fn(c,ar,C2,Z,H,r+d1-d2,negative=True)
    hw.load_words(c,ar,k,{row:(0,v[2]) for row,v in table.items()},([],C2))
    ar.free(C2);hops=since(c,start);stage('small_slope',start)
    start=mark(c);L=ar.take(m0)
    fn(c,ar,H,Z,L,r-d1)
    lops=since(c,start);stage('low_product',start)
    start=mark(c);phased(c,ar,L,e,-1);stage('low_phase',start)
    undo(c,lops);ar.free(L);undo(c,hops);ar.free(H)
    # The independent high slope is loaded after clearing the low slope.
    start=mark(c);J=ar.take(wJ)
    if mode=='fused':
        consts={row:v[0] for row,v in table.items()};width=wA
    elif mode=='guard':
        upper={row:(v[0]>>m1)-1 for row,v in table.items()}
        assert all(v>=0 for v in upper.values())
        consts={row:v[0]-(upper[row]<<m1) for row,v in table.items()}
        assert all((1<<m1)<=v<(2<<m1) for v in consts.values())
        width=m1+1
    else:
        consts={row:0 for row in table};width=m1
    A=ar.take(width)
    hw.load_words(c,ar,k,{row:(consts[row],v[3]) for row,v in table.items()},(A,J))
    mul_ext(c,ar,fn,J,Z,A,r-d1-t,negative=(mode!='separate'))
    aops=since(c,start);stage('high_product',start)
    start=mark(c);phased(c,ar,A,e,-1 if mode=='separate' else 1);stage('high_phase',start)
    undo(c,aops);ar.free(A,J)
    if mode!='fused':
        start=mark(c)
        vals=upper if mode=='guard' else {row:v[0] for row,v in table.items()}
        B=ar.take(max(v.bit_length() for v in vals.values()))
        hw.load_words(c,ar,k,{row:(v,0) for row,v in vals.items()},(B,[]))
        bops=since(c,start);stage('constant_lookup',start)
        start=mark(c);phased(c,ar,B,e-m1 if mode=='guard' else e);stage('constant_phase',start)
        undo(c,bops);ar.free(B)
    undo(c,normops);assert ar.busy==set(range(BASE))
    return c,stages

def certify_fine(c,tab,p):
    v=np.arange(1<<W,dtype=np.uint32);s=np.zeros_like(v)
    for amount in SHIFTS:
        flag=(v>>(W-amount))==0
        v=np.where(flag,v<<amount,v)
        s+=flag.astype(np.uint32)*(amount//2)
    expect=np.left_shift(tab[v],s.astype(np.uint64))<<np.uint64(64-35-p)
    planes=[0]*64;exact_phase(c,planes,1)
    assert all(x==pack((expect>>i)&1) for i,x in enumerate(planes))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='split-slope.kmx')
    p.add_argument('--receipt',default='split-slope-receipt.json')
    args=p.parse_args()
    lo,hi=fine_intervals(5);margin=float(F(1,10*D*2048));candidates=[]
    for spec in SPECS:
        out=fit_split(*spec,lo,hi)
        if out is None:continue
        table,tab,info=out;print(json.dumps(dict(classical=info)),flush=True)
        for name,fn in [('buffer',hw.mul_window),('direct',dw.direct_window)]:
            for mode in ('fused','guard','separate'):
                c,stages=build_split(table,info,fn,mode)
                raw=cost_proxy(c,c.ops,margin)
                entry=dict(spec=info,arithmetic=name,mode=mode,raw=raw,stages=stages)
                candidates.append((raw['score_proxy'],c,tab,entry))
    candidates.sort(key=lambda t:t[0])
    short=[]
    for arith in ('buffer','direct'):
        for mode in ('fused','guard','separate'):
            short.append(next(x for x in candidates if x[3]['arithmetic']==arith and x[3]['mode']==mode))
    tested=[]
    for _,c,tab,e in short:
        ops,_,erased=replay_cert(c,True);c.ops=ops
        row=cost_proxy(c,ops,margin)
        print(json.dumps(dict(architecture=e,selected=row,erased=erased)),flush=True)
        tested.append((row['score_proxy'],c,tab,e,row,erased))
    _,c,tab,e,row,erased=min(tested,key=lambda x:x[0])
    certify_fine(c,tab,e['spec']['p']);save_ops(c.ops,args.out)
    receipt=dict(mode='split_slope_fine_grid',selected=row,architecture=e,
       erased=erased,valid_inputs=N,all_basis_inputs=1<<W,exact_phase_equality=True,
       all_branches_certified=True,architectures_screened=len(candidates),
       alternatives=[dict(architecture=a,selected=q,erased=z) for _,_,_,a,q,z in tested],
       sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(receipt,f,indent=2)
    print(json.dumps(receipt),flush=True)
