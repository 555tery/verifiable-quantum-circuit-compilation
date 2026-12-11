"""INV-048: streamed coefficient digits and cyclic scale phase."""
import split_slope as ss
import horner_window as hw
import direct_window as dw
import block_phase as bp
from deferred_lookup import Deferred,vector_load
from split_slope import *

def cycles(n,d):
    seen=set();pairs=[]
    for i in range(n):
        if i in seen:continue
        cyc=[];j=i
        while j not in seen:
            seen.add(j);cyc.append(j);j=(j+d)%n
        pairs.extend((cyc[0],j) for j in cyc[1:])
    return pairs

def cyclic_phase(c,ar,word,e,sign=1):
    w=len(word);n=max(11,w);pad=ar.take(n-w);A=word+pad
    start=mark(c)
    flags={amount//2:W+i for i,amount in enumerate(SHIFTS)}
    for d,flag in flags.items():
        for i,j in cycles(n,d):
            a,b=A[i],A[j]
            c.add('CX',a,b);c.add('CCX',flag,b,a);c.add('CX',a,b)
    rot=since(c,start)
    for i in range(10,n):
        phase_angle(c,A[i],sign*(1<<i),1<<e)
    for i in range(10):
        t=i+1;j=(t&-t).bit_length()-1
        b=flags[1<<j];work=ar.take(3-j);start=mark(c)
        for k,q in zip(range(j+1,4),work):
            a=flags[1<<k]
            if not (t>>k&1):
                c.add('CX',a,q);c.add('CX',b,q)
            c.add('CCX',a,b,q);b=q
        prep=since(c,start);tmp=ar.take(1)[0]
        c.add('CCX',A[i],b,tmp);c.add('CX',tmp,A[i])
        phase_angle(c,A[i],sign*(1<<i),1<<e)
        if n+i<w+10:phase_angle(c,tmp,sign*(1<<(n+i)),1<<e)
        c.add('CX',tmp,A[i]);c.add('CCX',A[i],b,tmp)
        undo(c,prep);ar.free(work,[tmp])
    undo(c,rot);ar.free(pad)

def test_cyclic():
    count=0
    for w in range(1,11):
        n=max(w,11);plan=[cycles(n,d) for d in (1,2,4,8)]
        for s in range(11):
            for q in range(1<<w):
                v=q
                for j,pairs in enumerate(plan):
                    if s>>j&1:
                        for a,b in pairs:
                            if ((v>>a)^(v>>b))&1:v^=(1<<a)|(1<<b)
                actual=sum(((v>>i)&1)<<(i+(n if i<s else 0)) for i in range(n))
                assert actual==q<<s;count+=1
    return count

def build(table,info,kind,digit,phase_style,mode,load_l):
    c=Circuit();ar=Arena();stages={}
    k,p,d1,d2,t,r=map(info.get,('k','p','d1','d2','t','r'))
    wA,wB,wC,wJ=info['widths'];m0,m1=info['low_window'],info['high_window']
    Z=list(range(r));e=35+p;de=Deferred(k)
    fn=dw.direct_window if kind=='direct' else hw.mul_window
    def load(values,regs):vector_load(c,ar,k,values,regs,load_l)
    def phase(A,den,sign=1):
        if phase_style=='cyclic' and len(A)>=11:cyclic_phase(c,ar,A,den,sign)
        else:ss.phased(c,ar,A,den,sign)
    def stage(name,start):
        ops=since(c,start);stages[name]=dict(CCX=sum(o[0]=='CCX' for o in ops),
                         operations=len(ops),peak=c.summary()['qubits'])
    start=mark(c)
    for op in Normalizer(0).build().ops:c.add(*op)
    normops=since(c,start);stage('normalize',start)
    H=ar.take(wB);start=mark(c)
    # Stream digits of C, shifting the product window by each digit offset.
    # Jointly load B and the first C digit. At every disposal the C digit
    # is exactly a function of the unchanged high address.
    digits=list(range(0,wC,digit or wC))
    def part(i,forward,first=False,last=False):
        width=min(digit or wC,wC-i);C2=ar.take(width)
        cv={row:(v[1] if first or last else 0,(v[2]>>i)&((1<<width)-1))
            for row,v in table.items()}
        if first:load(cv,(H,C2))
        else:load(cv,([],C2))
        ss.mul_ext(c,ar,fn,C2,Z,H,r+d1-d2-i,negative=forward)
        if last:de.measure(c,cv,(H,C2))
        else:de.measure(c,cv,([],C2))
        ar.free(C2)
    for j,i in enumerate(digits):part(i,True,first=(j==0))
    stage('stream_slope',start)
    start=mark(c);L=ar.take(m0);p0=mark(c)
    fn(c,ar,H,Z,L,r-d1);lp=since(c,p0)
    phase(L,e,-1);undo(c,lp);ar.free(L);stage('low_phase',start)
    start=mark(c)
    for j,i in enumerate(reversed(digits)):part(i,False,last=(j==len(digits)-1))
    ar.free(H);stage('restore_stream',start)
    start=mark(c);J=ar.take(wJ)
    if mode=='fused':
        av={row:v[0] for row,v in table.items()};aw=wA
    else:
        vals={row:(v[0]>>m1)-1 for row,v in table.items()}
        assert all(v>=0 for v in vals.values())
        av={row:v[0]-(vals[row]<<m1) for row,v in table.items()};aw=m1+1
    A=ar.take(aw);aj={row:(av[row],v[3]) for row,v in table.items()}
    load(aj,(A,J));p0=mark(c);ss.mul_ext(c,ar,fn,J,Z,A,r-d1-t,negative=True)
    ap=since(c,p0);phase(A,e);undo(c,ap);de.measure(c,aj,(A,J));ar.free(A,J)
    stage('high_phase',start)
    if mode=='guard':
        start=mark(c);B=ar.take(max(v.bit_length() for v in vals.values()))
        bv={row:(v,0) for row,v in vals.items()}
        load(bv,(B,[]));phase(B,e-m1);de.measure(c,bv,(B,[]));ar.free(B)
        stage('constant_phase',start)
    start=mark(c);de.correct(c,ar,4);stage('joint_correction',start)
    undo(c,normops);assert ar.busy==set(range(BASE))
    return c,stages

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='streamed-digits.kmx')
    p.add_argument('--receipt',default='streamed-digits-receipt.json')
    args=p.parse_args()
    checks=dict(cyclic_word_scale_pairs=test_cyclic())
    print(json.dumps(checks),flush=True)
    lo,hi=ss.fine_intervals(5);margin=float(F(1,10*D*2048));best={};n=0
    for spec in (ss.SPECS[0],ss.SPECS[2],ss.SPECS[4],ss.SPECS[-1]):
        out=ss.fit_split(*spec,lo,hi)
        if out is None:continue
        table,tab,info=out
        for digit in (0,4,7):
            for phase_style in ('padded','cyclic'):
                for mode in ('fused','guard'):
                    for kind in ('direct','buffer'):
                        for l in (0,3):
                            c,stages=build(table,info,kind,digit,phase_style,mode,l)
                            raw=cost_proxy(c,c.ops,margin);n+=1
                            entry=dict(spec=info,digit=digit,phase_style=phase_style,
                                       mode=mode,arithmetic=kind,load_l=l,raw=raw,stages=stages)
                            key=(digit,phase_style,kind)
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
    receipt=dict(mode='streamed_digits_cyclic_phase',selected=row,architecture=e,
       erased=erased,tests=checks,valid_inputs=N,all_basis_inputs=1<<W,
       exact_phase_equality=True,all_branches_certified=True,architectures_screened=n,
       alternatives=[dict(architecture=a,selected=q,erased=z) for _,_,_,a,q,z in tested],
       sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(receipt,f,indent=2)
    print(json.dumps(receipt),flush=True)
