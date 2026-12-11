"""INV-051: signed inner product windows with exact refitted intercepts."""
import split_slope as ss
import horner_window as hw
import direct_window as dw
import block_phase as bp
import streamed_digits as sd
import signed_radix as sr
from deferred_lookup import Deferred,vector_load
from split_slope import *

def signed_keep(a,z,h,policy):
    out=np.zeros_like(z)
    for i,d in enumerate(sr.digits(int(a),policy)):
        j=2*i-h
        out+=d*(z<<j if j>=0 else z>>(-j))
    return out

def test_defect():
    n=0
    for a in range(256):
        for z in range(64):
            for h in range(9):
                def T(j):return z>>(h-j) if j<h else z<<(j-h)
                for policy in ('positive_two','negative_two'):
                    carry=0;corr=0;v=0
                    for i,d in enumerate(sr.digits(a,policy)):
                        j=2*i;b=(a>>j)&3;c=(b+carry-d)//4
                        assert b+carry==d+4*c
                        e0=T(j+1)-2*T(j);e1=T(j+2)-2*T(j+1)
                        corr+=((b>>1)-2*c)*e0-c*e1
                        v+=d*T(j);carry=c
                    assert carry==0 and v+corr==sum(((a>>j)&1)*T(j) for j in range(8))
                    n+=1
    return n

def fit_signed(k,p,d1,d2,t,policy,lo,hi):
    r=20-k;z=np.arange(1<<r,dtype=np.int64);widths=[0]*4
    m0=m1=0;worst=0;span=1<<60;table={}
    tab=np.zeros(1<<W,dtype=np.uint64)
    for row in range(1<<k,4<<k):
        a,b,c=hw.coeff(k,row,p);b=(b+(1<<d1)//2)>>d1;c=(c+(1<<d2)//2)>>d2
        cut1=r+d1-d2;cut2=r-d1
        P=signed_keep(c,z,cut1,policy);om=c*z-(P<<cut1)
        bias=(int(om.min())+int(om.max())+(1<<cut1))//(2<<cut1)
        B=b-bias;J=(B>>t)-1;B0=B-(J<<t)
        if J<0 or int(P.max())>B0 or int(P.min())<B0-(1<<(t+1))+1:return None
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
             normalized_points=hw.V1-hw.V0,exact_integer_intervals=True,policy=policy)


def groups(table,policy,chunk):
    words,plan,nflags=sr.pack_digits({row:v[2] for row,v in table.items()},policy)
    out=[]
    for start in range(0,len(plan),chunk or len(plan)):
        sub=plan[start:start+(chunk or len(plan))]
        old=sorted({a for desc in sub for t,a in desc if t=='wire'})
        ids={a:i for i,a in enumerate(old)}
        remap=[[(t,ids[a] if t=='wire' else a) for t,a in desc] for desc in sub]
        vals={row:sum(((w>>a)&1)<<i for i,a in enumerate(old)) for row,w in words.items()}
        out.append((start,remap,vals,len(old)))
    return out,nflags

def window_add(c,ar,Z,Y,Freg,start,plan,h):
    for i,desc in enumerate(plan,start):
        j=2*i-h
        off=max(0,j);drop=max(0,-j)
        if off>=len(Y) or drop>=len(Z):continue
        sr.signed_digit(c,ar,Z[drop:],Y[off:],*(sr.flag(f,Freg) for f in desc))

def build(table,info,kind,chunk,width,load_l):
    c=Circuit();ar=Arena();stages={}
    k,p,d1,d2,t,r=map(info.get,('k','p','d1','d2','t','r'))
    wA,wB,wC,wJ=info['widths'];m0,m1=info['low_window'],info['high_window']
    Z=list(range(r));e=35+p;de=Deferred(k)
    fn=dw.direct_window if kind=='direct' else hw.mul_window
    def load(values,regs):vector_load(c,ar,k,values,regs,load_l)
    def phase(A,den,sign=1):
        if len(A)>=11:sd.cyclic_phase(c,ar,A,den,sign)
        else:ss.phased(c,ar,A,den,sign)
    def stage(name,start):
        ops=since(c,start);stages[name]=dict(CCX=sum(o[0]=='CCX' for o in ops),
                         operations=len(ops),peak=c.summary()['qubits'])
    start=mark(c)
    for op in Normalizer(0).build().ops:c.add(*op)
    normops=since(c,start);stage('normalize',start)
    plan,nflags=groups(table,info['policy'],chunk)
    H=ar.take(wB)
    def part(group,forward,first=False,last=False):
        offset,desc,vals,n=group;Freg=ar.take(n)
        bv={row:(v[1] if first or last else 0,vals[row]) for row,v in table.items()}
        load(bv,(H if first else [],Freg))
        s0=mark(c);window_add(c,ar,Z,H,Freg,offset,desc,r+d1-d2)
        if forward:c.ops[s0:]=list(reversed(since(c,s0)))
        de.measure(c,bv,(H if last else [],Freg));ar.free(Freg)
    start=mark(c)
    for j,g in enumerate(plan):part(g,True,first=(j==0))
    stage('signed_slope',start)
    start=mark(c)
    if width:
        for lo,hi,n in bp.blocks(len(H),len(Z),r-d1,width):
            Y=ar.take(n);s0=mark(c)
            bp.block_add(c,ar,H,Z,Y,r-d1,lo,hi,kind)
            pre=since(c,s0);phase(Y,e-lo,-1);undo(c,pre);ar.free(Y)
    else:
        L=ar.take(m0);s0=mark(c);fn(c,ar,H,Z,L,r-d1)
        pre=since(c,s0);phase(L,e,-1);undo(c,pre);ar.free(L)
    stage('low_phase',start)
    start=mark(c)
    for j,g in enumerate(reversed(plan)):part(g,False,last=(j==len(plan)-1))
    ar.free(H);stage('restore_signed_slope',start)
    start=mark(c)
    upper={row:(v[0]>>m1)-1 for row,v in table.items()}
    assert all(v>=0 for v in upper.values())
    aj={row:(v[0]-(upper[row]<<m1),v[3]) for row,v in table.items()}
    A=ar.take(m1+1);J=ar.take(wJ)
    load(aj,(A,J));s0=mark(c);ss.mul_ext(c,ar,fn,J,Z,A,r-d1-t,negative=True)
    pre=since(c,s0);phase(A,e);undo(c,pre)
    de.measure(c,aj,(A,J));ar.free(A,J);stage('high_phase',start)
    start=mark(c);B=ar.take(max(v.bit_length() for v in upper.values()))
    bv={row:(v,0) for row,v in upper.items()}
    load(bv,(B,[]));phase(B,e-m1);de.measure(c,bv,(B,[]))
    ar.free(B);stage('constant_phase',start)
    start=mark(c);de.correct(c,ar,4);stage('joint_correction',start)
    undo(c,normops);assert ar.busy==set(range(BASE))
    return c,stages,dict(flags=nflags,groups=[g[3] for g in plan])

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='signed-window.kmx')
    p.add_argument('--receipt',default='signed-window-receipt.json')
    args=p.parse_args()
    checks=dict(defect_cases=test_defect(),digit_macro_states=sr.test_macro())
    print(json.dumps(checks),flush=True)
    lo,hi=ss.fine_intervals(5);margin=float(F(1,10*D*2048));best={};n=0
    for spec in (ss.SPECS[0],ss.SPECS[2],ss.SPECS[4],ss.SPECS[-1]):
        for policy in ('positive_two','negative_two'):
            out=fit_signed(*spec,policy,lo,hi)
            if out is None:continue
            table,tab,info=out;print(json.dumps(dict(classical=info)),flush=True)
            for chunk in (0,2,3):
                for kind in ('direct','buffer'):
                    for width in (0,9):
                        for l in (0,3):
                            c,stages,ds=build(table,info,kind,chunk,width,l)
                            raw=cost_proxy(c,c.ops,margin);n+=1
                            entry=dict(spec=info,kind=kind,chunk=chunk,width=width,
                                load_l=l,digits=ds,raw=raw,stages=stages)
                            key=(chunk,kind,policy)
                            if key not in best or raw['score_proxy']<best[key][0]:
                                best[key]=(raw['score_proxy'],c,tab,entry)
    tested=[]
    for _,c,tab,e in best.values():
        ops,_,erased=replay_cert(c,True);c.ops=ops
        row=cost_proxy(c,ops,margin)
        print(json.dumps(dict(architecture=e,selected=row,erased=erased)),flush=True)
        tested.append((row['score_proxy'],c,tab,e,row,erased))
    _,c,tab,e,row,erased=min(tested,key=lambda x:x[0])
    ss.certify_fine(c,tab,e['spec']['p']);save_ops(c.ops,args.out)
    receipt=dict(mode='signed_inner_window_refit',selected=row,architecture=e,
       erased=erased,tests=checks,valid_inputs=N,all_basis_inputs=1<<W,
       exact_phase_equality=True,all_branches_certified=True,architectures_screened=n,
       alternatives=[dict(architecture=a,selected=q,erased=z) for _,_,_,a,q,z in tested],
       sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(receipt,f,indent=2)
    print(json.dumps(receipt),flush=True)
