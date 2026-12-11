"""INV-042: correlated nested product windows and split phase accumulator.
Exact normalized-grid interval fit, then complete reversible synthesis.
"""
from newton_window import *
from fractions import Fraction as F
V0=1<<20;V1=1<<22
SPECS=((6,6,2,3),(7,4,1,2),(7,5,2,3),(7,6,3,4),(8,5,2,3),(8,6,4,5))

def intervals():
    lo2=(C*(10*D-9))**2;hi2=(C*(10*D+9))**2;dd=(10*D)**2
    def lower(x):
        d=dd*x;q=isqrt(lo2//d);return q+int(q*q*d<lo2)
    lo=np.fromiter((lower(x) for x in range(V0,V1)),dtype=np.int64,count=V1-V0)
    hi=np.fromiter((isqrt(hi2//(dd*x)) for x in range(V0,V1)),dtype=np.int64,count=V1-V0)
    return lo,hi

def keep(a,z,cut):
    out=np.zeros_like(z)
    for i in range(int(np.max(a)).bit_length() if isinstance(a,np.ndarray) else a.bit_length()):
        b=(a>>i)&1;j=max(0,cut-i)
        out+=b*((z>>j)<<(i+j-cut))
    return out

def coeff(k,row,p):
    rho=F(1,2*row+1);center=F(2*row+1,2**(k+1))
    vals=[1+rho/2+3*rho*rho/8+15*rho**3/64,
          rho+3*rho*rho/2+15*rho**3/32,3*rho*rho/2]
    out=[]
    for a in vals:
        a=F(a)*(1<<(25+p));n=a.numerator**2*center.denominator
        d=a.denominator**2*center.numerator;q=isqrt(n//d)
        out.append(q+int(4*n>=d*(2*q+1)**2))
    return out

def fit(k,p,d1,d2,lo,hi):
    r=20-k;z=np.arange(1<<r,dtype=np.int64);S=1<<p;table={}
    worst=0;minwidth=2**60;mxL=0;tab=np.zeros(1<<W,dtype=np.uint64)
    for row in range(1<<k,4<<k):
        a,b,c=coeff(k,row,p);c=(c+(1<<d2)//2)>>d2;b=(b+(1<<d1)//2)>>d1
        cut1=r+d1-d2;cut2=r-d1
        P=keep(c,z,cut1);om=c*z-(P<<cut1)
        bias=(int(om.min())+int(om.max())+(1<<cut1))//(2<<cut1)
        B=b-bias;H=B-P
        if np.min(H)<0:return None
        L=keep(H,z,cut2);a0=(row<<r)-V0
        l=lo[a0:a0+len(z)];u=hi[a0:a0+len(z)]
        mn=int(np.max(l*S+L-S//2));mx=int(np.min((u+1)*S+L-1-S//2))
        if mn>mx:return None
        A=min(mx,max(mn,a));q=(A-L+S//2)>>p
        assert np.all(q>=l) and np.all(q<=u)
        assert np.all(q>=0) and np.all(q<=G)
        minwidth=min(minwidth,mx-mn);table[row]=(A+S//2,B,c)
        mxL=max(mxL,int(L.max()));V=(row<<r)+z
        tab[row<<r:(row+1)<<r]=q.astype(np.uint64)
        worst=max(worst,float(np.max(np.abs(q-C/np.sqrt(V))*D*np.sqrt(V)/C)))
    widths=[max(t[j].bit_length() for t in table.values()) for j in range(3)]
    m=mxL.bit_length()
    assert all(t[0]>=(1<<m) for t in table.values())
    info=dict(k=k,p=p,d1=d1,d2=d2,r=r,widths=widths,window=m,
              min_intercept_interval_width=minwidth,worst_ratio=worst,
              normalized_points=V1-V0,exact_integer_intervals=True)
    return table,tab,info

def load_words(c,ar,k,values,regs):
    flags=ar.take(k+2)
    trie={(k+2,row):vals for row,vals in values.items()}
    lookup(c,trie,*regs,flags)
    ar.free(flags)

def scale_phase(c,ar,word,exponent):
    pad=ar.take(10);reg=word+pad
    start=mark(c);shift(c,reg);ops=since(c,start)
    for j,q in enumerate(reg):phase_angle(c,q,1<<j,1<<exponent)
    undo(c,ops);ar.free(pad)

def build_horner(table,info,split):
    c=Circuit();ar=Arena();stages={}
    k,p,d1,d2,r=map(info.get,('k','p','d1','d2','r'))
    w0,w1,w2=info['widths'];m=info['window'];Z=list(range(r))
    def stage(name,start):
        ops=since(c,start);stages[name]=dict(CCX=sum(o[0]=='CCX' for o in ops),
                         operations=len(ops),peak=c.summary()['qubits'])
    start=mark(c)
    for op in Normalizer(0).build().ops:c.add(*op)
    normops=since(c,start);stage('normalize',start)
    start=mark(c);H=ar.take(w1);C2=ar.take(w2)
    load_words(c,ar,k,{row:(t[1],t[2]) for row,t in table.items()},(H,C2))
    mul_window(c,ar,C2,Z,H,r+d1-d2,negative=True)
    # XOR the same table into C2 only. H must remain intact.
    load_words(c,ar,k,{row:(0,t[2]) for row,t in table.items()},([],C2))
    ar.free(C2);hops=since(c,start);stage('inner_horner',start)
    start=mark(c)
    if split:
        hi={row:max(0,(t[0]>>m)-1) for row,t in table.items()}
        low={row:t[0]-(hi[row]<<m) for row,t in table.items()}
        assert all((1<<m)<=a<(2<<m) for a in low.values())
        A=ar.take(m+1)
        vals=low
    else:
        A=ar.take(w0);vals={row:t[0] for row,t in table.items()}
    load_words(c,ar,k,{row:(v,0) for row,v in vals.items()},(A,[]))
    mul_window(c,ar,H,Z,A,r-d1,negative=True)
    aops=since(c,start);stage('outer_horner',start)
    start=mark(c);scale_phase(c,ar,A[p:],35);stage('low_phase' if split else 'phase',start)
    undo(c,aops);ar.free(A)
    undo(c,hops);ar.free(H)
    if split:
        start=mark(c);B=ar.take(max(v.bit_length() for v in hi.values()))
        load_words(c,ar,k,{row:(v,0) for row,v in hi.items()},(B,[]))
        bops=since(c,start);stage('high_lookup',start)
        start=mark(c);scale_phase(c,ar,B,35-m+p);stage('high_phase',start)
        undo(c,bops);ar.free(B)
    undo(c,normops);assert ar.busy==set(range(BASE))
    return c,stages

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='horner-window.kmx')
    p.add_argument('--receipt',default='horner-window-receipt.json')
    args=p.parse_args()
    lo,hi=intervals();margin=float(F(1,10*D*2048));candidates=[]
    for spec in SPECS:
        fitout=fit(*spec,lo,hi)
        if fitout is None:continue
        table,tab,info=fitout
        print(json.dumps(dict(classical=info)),flush=True)
        for split in (False,True):
            c,stages=build_horner(table,info,split)
            raw=cost_proxy(c,c.ops,margin)
            ops,_,erased=replay_cert(c,True);c.ops=ops
            row=cost_proxy(c,ops,margin)
            print(json.dumps(dict(spec=info,split=split,raw=raw,selected=row,erased=erased,stages=stages)),flush=True)
            candidates.append((row['score_proxy'],c,info,tab,row,raw,stages,erased,split))
    assert candidates
    _,c,info,tab,row,raw,stages,erased,split=min(candidates,key=lambda x:x[0])
    certify(c,tab);save_ops(c.ops,args.out)
    receipt=dict(mode='nested_horner_windows',split=split,selected=row,raw=raw,
       stages=stages,spec=info,erased=erased,valid_inputs=N,all_basis_inputs=1<<W,
       exact_phase_equality=True,all_branches_certified=True,
       alternatives=[dict(spec=s,selected=q,raw=r0,split=sp) for _,_,s,_,q,r0,_,_,sp in candidates],
       sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(receipt,f,indent=2)
    print(json.dumps(receipt),flush=True)
