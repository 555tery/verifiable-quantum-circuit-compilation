"""INV-046: defer all lookup erasure phases and share one address traversal."""
import horner_window as hw
import hybrid_carry as hc
from horner_window import *
from boolean_basis import monomials
from ranked_qrom import rank_anf

def walk(c,controls,flags,blocks,visit):
    n=len(controls);assert n and len(flags)==n
    nodes={(d,h>>(n-d)) for h in blocks for d in range(n+1)}
    def go(d,p):
        if d==n:
            visit(p,flags[-1]);return
        t=flags[d];q=controls[d]
        op=('CX',q,t) if d==0 else ('CCX',flags[d-1],q,t)
        toggle=('X',t) if d==0 else ('CX',flags[d-1],t)
        c.add(*op)
        if (d+1,2*p+1) in nodes:go(d+1,2*p+1)
        if (d+1,2*p) in nodes:
            c.add(*toggle);go(d+1,2*p);c.add(*toggle)
        c.add(*op)
    if blocks:go(0,0)

def pack_table(k,values,regs):
    words=[0]*(1<<(k+2));outputs=[]
    for col,reg in enumerate(regs):
        n=len(outputs);outputs.extend(reg)
        if reg:
            for a,v in values.items():
                assert 0<=v[col]<(1<<len(reg))
                words[a]|=v[col]<<n
    return words,outputs

def anf(values,l):
    a=list(values)
    for i in range(l):
        for j in range(1<<l):
            if j>>i&1:a[j]^=a[j^(1<<i)]
    return a

def vector_load(c,ar,k,values,regs,l):
    if not l:return hw.load_words(c,ar,k,values,regs)
    words,outputs=pack_table(k,values,regs);r=20-k;high=k+2-l
    blocks={h:rank_anf(words[h<<l:(h+1)<<l],l)
            for h in range(1<<high) if any(words[h<<l:(h+1)<<l])}
    work=ar.take((1<<l)-1-l);flags=ar.take(high);tmp=ar.take(1)[0]
    start=mark(c);low=monomials(c,list(range(r,r+l)),iter(work))
    prep=since(c,start)
    def fan(word,wire):
        while word:
            b=word&-word;word^=b;c.add('CX',wire,outputs[b.bit_length()-1])
    def leaf(h,H):
        v,pairs=blocks[h];fan(v,H)
        for word,form in pairs:
            qs=[low[m] for m in range(1,1<<l) if form>>m&1]
            a=qs[0]
            for q in qs[1:]:c.add('CX',q,a)
            if word.bit_count()==1:c.add('CCX',H,a,outputs[word.bit_length()-1])
            else:
                c.add('CCX',H,a,tmp);fan(word,tmp);c.add('CCX',H,a,tmp)
            for q in reversed(qs[1:]):c.add('CX',q,a)
    walk(c,list(range(W-1,r+l-1,-1)),flags,blocks,leaf)
    undo(c,prep);ar.free(work,flags,[tmp])

class Deferred:
    def __init__(self,k):
        self.k=k;self.words=[0]*(1<<(k+2));self.next=1
    def measure(self,c,values,regs):
        words,outputs=pack_table(self.k,values,regs)
        for i,q in enumerate(outputs):c.ops.append(('HMR',q,self.next+i))
        for a,w in enumerate(words):self.words[a]|=w<<self.next
        self.next+=len(outputs)
    def correct(self,c,ar,l):
        k=self.k;r=20-k;high=k+2-l
        blocks={h:anf(self.words[h<<l:(h+1)<<l],l)
                for h in range(1<<high) if any(self.words[h<<l:(h+1)<<l])}
        work=ar.take((1<<l)-l);flags=ar.take(high)
        start=mark(c);low=monomials(c,list(range(r,r+l)),iter(work),True)
        prep=since(c,start)
        def leaf(h,H):
            for m,word in enumerate(blocks[h]):
                while word:
                    b=word&-word;word^=b
                    c.ops.append(('CZIF',H,low[m],b.bit_length()-1))
        walk(c,list(range(W-1,r+l-1,-1)),flags,blocks,leaf)
        undo(c,prep);ar.free(work,flags)

def build(table,info,split,fn,load_l,erase_l):
    c=Circuit();ar=Arena();stages={}
    k,p,d1,d2,r=map(info.get,('k','p','d1','d2','r'))
    w0,w1,w2=info['widths'];m=info['window'];Z=list(range(r))
    de=Deferred(k)
    def stage(name,start):
        ops=since(c,start);stages[name]=dict(CCX=sum(o[0]=='CCX' for o in ops),
                         operations=len(ops),peak=c.summary()['qubits'])
    def load(values,regs):vector_load(c,ar,k,values,regs,load_l)
    bc={row:(v[1],v[2]) for row,v in table.items()}
    co={row:(v[2],0) for row,v in table.items()}
    start=mark(c)
    for op in Normalizer(0).build().ops:c.add(*op)
    normops=since(c,start);stage('normalize',start)
    start=mark(c);H=ar.take(w1);C2=ar.take(w2)
    load(bc,(H,C2));fn(c,ar,C2,Z,H,r+d1-d2,negative=True)
    de.measure(c,co,(C2,[]));ar.free(C2)
    stage('inner_horner',start)
    start=mark(c)
    if split:
        hi={row:(v[0]>>m)-1 for row,v in table.items()}
        assert all(v>=0 for v in hi.values())
        vals={row:v[0]-(hi[row]<<m) for row,v in table.items()}
        A=ar.take(m+1)
    else:
        vals={row:v[0] for row,v in table.items()};A=ar.take(w0)
    av={row:(v,0) for row,v in vals.items()}
    load(av,(A,[]))
    startmul=mark(c);fn(c,ar,H,Z,A,r-d1,negative=True)
    aops=since(c,startmul);stage('outer_horner',start)
    start=mark(c);hw.scale_phase(c,ar,A[p:],35);stage('phase',start)
    start=mark(c);undo(c,aops);de.measure(c,av,(A,[]));ar.free(A)
    C2=ar.take(w2);load(co,(C2,[]))
    fn(c,ar,C2,Z,H,r+d1-d2)
    de.measure(c,bc,(H,C2));ar.free(H,C2)
    stage('restore_arithmetic',start)
    if split:
        start=mark(c);B=ar.take(max(v.bit_length() for v in hi.values()))
        bv={row:(v,0) for row,v in hi.items()}
        load(bv,(B,[]));hw.scale_phase(c,ar,B,35-m+p)
        de.measure(c,bv,(B,[]));ar.free(B);stage('high_phase',start)
    start=mark(c);de.correct(c,ar,erase_l);stage('joint_correction',start)
    undo(c,normops);assert ar.busy==set(range(BASE))
    return c,stages,de.next-1

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='deferred-lookup.kmx')
    p.add_argument('--receipt',default='deferred-lookup-receipt.json')
    args=p.parse_args()
    lo,hi=hw.intervals();margin=float(F(1,10*D*2048));best={};n=0
    hc.EXTRA=0;hc.ORIENT='space';hc.PLACEMENT='low'
    for spec in hw.SPECS:
        out=hw.fit(*spec,lo,hi)
        if out is None:continue
        table,tab,info=out
        for split in (False,True):
            for name,fn in [('buffer',hw.mul_window),('hybrid',hc.hybrid_window)]:
                for l in (0,2,3):
                    # Correction scratch is allocated only after clearing
                    # every arithmetic word. Choose the exact tree bound.
                    k=info['k'];m=k+2
                    el=min((2,3,4),key=lambda a:2*((3*(1<<(m-a-2)))-1)+2*((1<<a)-1-a))
                    c,stages,labels=build(table,info,split,fn,l,el)
                    row=cost_proxy(c,c.ops,margin);n+=1
                    # Account for likely local uncomputation, but only
                    # exact replay determines the actual selected proxy.
                    e=dict(spec=info,split=split,arithmetic=name,load_l=l,
                           erase_l=el,labels=labels,raw=row,stages=stages)
                    key=(name,l)
                    if key not in best or row['score_proxy']<best[key][0]:
                        best[key]=(row['score_proxy'],c,tab,e)
    tested=[]
    for _,c,tab,e in best.values():
        ops,_,erased=replay_cert(c,True);c.ops=ops
        row=cost_proxy(c,ops,margin)
        print(json.dumps(dict(architecture=e,selected=row,erased=erased)),flush=True)
        tested.append((row['score_proxy'],c,tab,e,row,erased))
    _,c,tab,e,row,erased=min(tested,key=lambda x:x[0])
    certify(c,tab);save_ops(c.ops,args.out)
    receipt=dict(mode='deferred_joint_lookup_erasure',selected=row,architecture=e,
       erased=erased,valid_inputs=N,all_basis_inputs=1<<W,exact_phase_equality=True,
       all_branches_certified=True,architectures_screened=n,
       alternatives=[dict(architecture=a,selected=q,erased=z) for _,_,_,a,q,z in tested],
       sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(receipt,f,indent=2)
    print(json.dumps(receipt),flush=True)
