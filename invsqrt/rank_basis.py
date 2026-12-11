"""INV-024: dynamic affine-basis register synthesis.
Exact adaptive evaluation embedding; no dependence on verifier samples.
"""
from orthogonal_packing import *

ONE=1<<256
def bits(m):
    m&=ONE-1
    while m:
        b=m&-m;m^=b;yield b.bit_length()-1

def insert(rows,v,c=0):
    while v:
        k=v.bit_length()-1
        if k not in rows:
            rows[k]=(v,c);return
        b,d=rows[k];v^=b;c^=d

def solve(rows,v):
    c=0
    while v:
        k=v.bit_length()-1
        if k not in rows:return None
        b,d=rows[k];v^=b;c^=d
    return c

class RankCompiler:
    def __init__(self,c,width=W):
        self.src=c;self.width=width;self.size=1<<width;self.mask=(1<<self.size)-1
        x=np.arange(self.size,dtype=np.uint32)
        self.init=[pack((x>>i)&1) for i in range(width)]
        self.val=self.init.copy()
        sample=sorted(set([0]+[1<<i for i in range(width)]+Random(2401).sample(range(self.size),min(1024,self.size))))
        self.nsample=len(sample);self.smask=(1<<self.nsample)-1
        self.sig=[sum(((x>>j)&1)<<i for i,x in enumerate(sample)) for j in range(width)]
        self.active=set(range(width))
        self.expr=[1<<i for i in range(width)]+[0]*(max(width,c.summary()['qubits'])-width)
        self.out=Circuit();self.stats=Counter();self.enabled={}
        self.peak=width
    def ensure(self,p):
        assert p<256
        while len(self.val)<=p:self.val.append(0);self.sig.append(0)
    def alloc(self,minimum=0,exclude=()):
        p=minimum
        while p in self.active or p in exclude:p+=1
        self.ensure(p);assert self.val[p]==self.sig[p]==0
        return p
    def eval(self,e,sig=False):
        a=(self.smask if sig else self.mask) if e&ONE else 0
        arr=self.sig if sig else self.val
        for p in bits(e):
            assert p in self.active
            a^=arr[p]
        return a
    def lookup(self,v,s,exclude=None,extend=True):
        # The projection is injective on the current span. If it
        # identifies a new product with an old linear combination
        # incorrectly, one separating evaluation preserves injectivity.
        rows={}
        insert(rows,self.smask,ONE)
        for p in sorted(self.active):
            if p!=exclude:insert(rows,self.sig[p],1<<p)
        c=solve(rows,s)
        if c is None:return None
        actual=self.eval(c)
        if actual==v:return c
        assert extend and exclude is None
        witness=(actual^v).bit_length()-1
        for p in self.active:self.sig[p]|=((self.val[p]>>witness)&1)<<self.nsample
        self.smask|=1<<self.nsample;self.nsample+=1
        self.stats['separating_evaluations']+=1
        return None
    def cx(self,a,b):
        assert a!=b and a in self.active and b in self.active
        self.out.add('CX',a,b);self.val[b]^=self.val[a];self.sig[b]^=self.sig[a]
        self.expr=[e^(1<<a) if e>>b&1 else e for e in self.expr]
    def x(self,p):
        assert p in self.active
        self.out.add('X',p);self.val[p]^=self.mask;self.sig[p]^=self.smask
        self.expr=[e^ONE if e>>p&1 else e for e in self.expr]
    def make(self,e,p=None,exclude=()):
        if p is None:p=next(j for j in bits(e) if j not in exclude)
        assert e>>p&1 and p in self.active
        for j in bits(e^(1<<p)):self.cx(j,p)
        if e&ONE:self.x(p)
        return p
    def annihilator(self,t):
        rows={}
        for i,e in enumerate(self.expr):
            if i!=t:insert(rows,e&(ONE-1))
        missing=self.active-set(rows)
        if not missing:return 0
        assert len(missing)==1
        lam=1<<next(iter(missing))
        for k,(v,_) in sorted(rows.items()):
            if (v&lam).bit_count()%2:lam|=1<<k
        assert (self.expr[t]&lam).bit_count()%2
        assert all(not ((e&lam).bit_count()%2) for i,e in enumerate(self.expr) if i!=t)
        return lam
    def isolate(self,t,lam):
        e=self.expr[t];p=next(bits(e&lam));self.make(e,p)
        for j in bits(lam^(1<<p)):self.cx(p,j)
        assert self.expr[t]==1<<p
        assert all(not(e>>p&1) for i,e in enumerate(self.expr) if i!=t)
        return p
    def pair(self,a,b,exclude=()):
        e,f=self.expr[a],self.expr[b]
        assert e&(ONE-1) and f&(ONE-1) and (e^f)&(ONE-1)
        p=self.make(e,exclude=exclude)
        q=self.make(self.expr[b],exclude=(*exclude,p))
        assert self.expr[a]==1<<p and self.expr[b]==1<<q
        return p,q
    def relocate(self,p,q):
        # q is an empty physical register; no measurement on input wires.
        assert p in self.active and q not in self.active
        self.ensure(q);assert self.val[q]==self.sig[q]==0
        self.out.add('CX',p,q);self.out.add('CX',q,p)
        self.val[q],self.val[p]=self.val[p],0
        self.sig[q],self.sig[p]=self.sig[p],0
        self.expr=[e^((1<<p)|(1<<q)) if e>>p&1 else e for e in self.expr]
        self.active.remove(p);self.active.add(q)
    def swap(self,p,q):
        if p==q:return
        self.ensure(q)
        if q not in self.active:self.relocate(p,q);return
        self.out.add('CX',p,q);self.out.add('CX',q,p);self.out.add('CX',p,q)
        self.val[p],self.val[q]=self.val[q],self.val[p]
        self.sig[p],self.sig[q]=self.sig[q],self.sig[p]
        self.expr=[e^((1<<p)|(1<<q)) if ((e>>p)^(e>>q))&1 else e for e in self.expr]
    def ccx(self,a,b,t):
        e,f=self.expr[a],self.expr[b]
        v=self.eval(e)&self.eval(f);s=self.eval(e,True)&self.eval(f,True)
        rep=self.lookup(v,s)
        lam=self.annihilator(t)
        if rep is not None and (not lam or not ((rep&lam).bit_count()%2)):
            self.expr[t]^=rep;self.stats['virtual_CCX']+=1;return
        if not lam:
            assert rep is None
            p,q=self.pair(a,b);u=self.alloc()
            self.out.add('CCX',p,q,u)
            self.val[u]=self.val[p]&self.val[q];self.sig[u]=self.sig[p]&self.sig[q]
            self.active.add(u);self.expr[t]^=1<<u
            self.stats['rank_extension']+=1
        else:
            u=self.isolate(t,lam);p,q=self.pair(a,b,(u,))
            self.out.add('CCX',p,q,u)
            self.val[u]^=self.val[p]&self.val[q];self.sig[u]^=self.sig[p]&self.sig[q]
            if rep is None:self.stats['rank_replacement']+=1
            else:
                r=self.lookup(self.val[u],self.sig[u],exclude=u,extend=False)
                assert r is not None
                for j in bits(r):self.out.add('CX',j,u)
                if r&ONE:self.out.add('X',u)
                self.val[u]=self.sig[u]=0;self.active.remove(u);self.expr[t]=r
                self.stats['rank_contraction_CCX']+=1
        self.peak=max(self.peak,len(self.active))
    def hmr(self,t,j):
        lam=self.annihilator(t)
        if not lam:
            # There is no physical copy to erase. Fix this virtual
            # outcome to zero and omit its phase corrections.
            self.expr[t]=0;self.enabled[j]=False
            self.stats['virtual_HMR']+=1;return
        p=self.isolate(t,lam)
        if p<self.width:
            q=self.alloc(self.width);self.relocate(p,q);p=q
        self.out.used.add(p);self.out.ops.append(('HMR',p,j))
        self.expr[t]=0;self.active.remove(p);self.val[p]=self.sig[p]=0
        self.enabled[j]=True;self.stats['rank_contraction_HMR']+=1
    def emit_cz(self,p,q,j):
        assert p!=q
        self.out.used.update((p,q));self.out.ops.append(('CZIF',p,q,j))
    def czlinear(self,e,j):
        if not e:return
        if e==ONE:
            p=self.alloc();self.out.add('X',p)
        else:p=self.make(e)
        q=self.alloc(exclude=(p,));self.out.add('X',q)
        self.emit_cz(p,q,j);self.out.add('X',q)
        if e==ONE:self.out.add('X',p)
    def cz(self,a,b,j):
        assert j in self.enabled
        if not self.enabled[j]:return
        e,f=self.expr[a],self.expr[b]
        if not e or not f or e^f==ONE:return
        if e==f:self.czlinear(e,j)
        elif e==ONE:self.czlinear(f,j)
        elif f==ONE:self.czlinear(e,j)
        else:
            p,q=self.pair(a,b);self.emit_cz(p,q,j)
    def phase(self,a,k):
        e=self.expr[a]
        if not e:return
        if e==ONE:p=self.alloc();self.out.add('X',p)
        else:p=self.make(e)
        self.out.used.add(p);self.out.ops.append(('Z_POW',p,k))
        if e==ONE:self.out.add('X',p)
    def run(self):
        for op,*v in self.src.ops:
            if op=='X':self.expr[v[0]]^=ONE
            elif op=='CX':self.expr[v[1]]^=self.expr[v[0]]
            elif op=='CCX':self.ccx(*v)
            elif op=='HMR':self.hmr(*v)
            elif op=='CZIF':self.cz(*v)
            elif op=='Z_POW':self.phase(*v)
            else:raise ValueError(op)
        assert all(not e for e in self.expr[self.width:])
        assert len(self.active)==self.width
        for i in range(self.width):
            p=self.make(self.expr[i],exclude=tuple(range(i)))
            self.swap(p,i)
            assert self.expr[i]==1<<i
        assert self.active==set(range(self.width))
        assert self.val[:self.width]==self.init and not any(self.val[self.width:])
        return self.out,dict(self.stats,peak_affine_rank=self.peak,projection_dimension=self.nsample)

def reconstruct(margin):
    words=support_center();_,plans,_=select_center(words,margin)
    raw=build_center(words,plans)
    baseops,_,_=replay_cert(raw,True);base=Circuit();base.used=raw.used.copy();base.ops=baseops
    core=build_center(words);coreops,_,_=replay_cert(core,True);core.ops=coreops
    fixed=cost_proxy(core,coreops,margin)
    sources=[('INV-021',base)]
    for desc in (False,True):
        packed=orthogonal_groups(words,desc)
        _,plans,_=select_packed(packed,margin,fixed)
        c=build_packed(packed,plans);ops,_,_=replay_cert(c,True);c.ops=ops
        sources.append(('orthogonal_'+str(desc),c))
    d,_=optimize(raw,margin)
    sources.append(('INV-022_centered',d))
    candidates=[]
    for name,c in sources:
        candidates.append((name,c))
        for alias in (False,True):
            e,_=compact(c,alias);candidates.append((name+'_compact_'+str(alias),e))
    candidates.sort(key=lambda t:cost_proxy(t[1],t[1].ops,margin)['score_proxy'])
    name,old=candidates[0]
    ops,_=collect(old);d=Circuit();d.used=old.used.copy();d.ops=ops
    if cost_proxy(d,ops,margin)['score_proxy']<cost_proxy(old,old.ops,margin)['score_proxy']:
        name+='_collected';old=d
    return base,name,old,sources

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='rank-basis.kmx')
    p.add_argument('--receipt',default='rank-basis-receipt.json')
    args=p.parse_args()
    cert,_,_=centered_bound(FH);margin=float((1-cert)/F(D*2048))
    base,parent,old,sources=reconstruct(margin)
    oldrow=cost_proxy(old,old.ops,margin)
    # First try the best reconstructed INV-023 and its best raw source.
    rawname,raw=min(sources,key=lambda t:cost_proxy(t[1],t[1].ops,margin)['score_proxy'])
    choices=[]
    for name,src in [(parent,old),(rawname,raw)]:
        c,s=RankCompiler(src).run()
        row=cost_proxy(c,c.ops,margin);choices.append((row['score_proxy'],name,c,row,s))
    _,name,c,row,s=min(choices,key=lambda a:a[0])
    planes=[0]*64
    exact_phase(base,planes,1);exact_phase(c,planes,-1)
    assert not any(planes)
    assert row['score_proxy']<oldrow['score_proxy'],(row,oldrow)
    save_ops(c.ops,args.out)
    receipt=dict(parent=parent,baseline=oldrow,selected_source=name,selected=row,rank_stats=s,
        alternatives=[dict(source=n,**r,rank_stats=t) for _,n,_,r,t in choices],
        all_basis_inputs=1<<W,all_branches_certified=True,exact_phase_equality=True,
        inherited_certified_ratio=float(cert),sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(receipt,f,indent=2)
    print(json.dumps(receipt),flush=True)
