"""INV-025: rank contractions by measurement rather than reverse multiplication."""
from rank_basis import *

class ContractionCompiler(RankCompiler):
    def __init__(self,c,width=W):
        super().__init__(c,width)
        self.measure_bit=1+max((v[-1] for v in c.ops if v[0] in ('HMR','CZIF')),default=0)

    def ccx(self,a,b,t):
        e,f=self.expr[a],self.expr[b]
        v=self.eval(e)&self.eval(f);s=self.eval(e,True)&self.eval(f,True)
        rep=self.lookup(v,s)
        lam=self.annihilator(t)
        if rep is None or not lam or not ((rep&lam).bit_count()%2):
            # lookup may have extended the projection; the parent recomputes
            # the product signature using the new evaluation embedding.
            return super().ccx(a,b,t)
        # t is independent but t+ab belongs to the surviving affine span.
        u=self.isolate(t,lam)
        p,q=self.pair(a,b,(u,))
        new=self.val[u]^(self.val[p]&self.val[q])
        news=self.sig[u]^(self.sig[p]&self.sig[q])
        r=self.lookup(new,news,exclude=u,extend=False)
        assert r is not None and not (r>>u&1)
        # The old t equals ab+r. HMR adds m*t/2; the following
        # conditional CZ corrections add m*(ab+r)/2.
        if u<self.width:
            slot=self.alloc(self.width);self.relocate(u,slot);u=slot
        j=self.measure_bit
        self.out.used.add(u);self.out.ops.append(('HMR',u,j))
        self.expr[t]=r
        self.active.remove(u);self.val[u]=self.sig[u]=0
        self.emit_cz(p,q,j)
        if r:
            k=self.alloc();self.out.add('X',k)
            for i in bits(r):self.emit_cz(i,k,j)
            if r&ONE:
                l=self.alloc(exclude=(k,));self.out.add('X',l)
                self.emit_cz(k,l,j);self.out.add('X',l)
            self.out.add('X',k)
        self.stats['measurement_rank_contraction']+=1

def test_contraction():
    # a,b,t=ab XOR a; t is independent modulo affine span.
    # Clearing via CCX yields a, so a paid inverse is unnecessary.
    c=Circuit()
    c.add('CCX',0,1,2);c.add('CX',0,2)
    c.add('CCX',0,1,2);c.add('CX',0,2)
    d,stats=ContractionCompiler(c,width=2).run()
    assert stats['measurement_rank_contraction']==1
    assert sum(o[0]=='CCX' for o in d.ops)==1

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='rank-contraction.kmx')
    p.add_argument('--receipt',default='rank-contraction-receipt.json')
    args=p.parse_args()
    test_contraction()
    cert,_,_=centered_bound(FH);margin=float((1-cert)/F(D*2048))
    base,parent,old,sources=reconstruct(margin)
    oldrow=cost_proxy(old,old.ops,margin)
    words=support_center();_,plans,_=select_center(words,margin)
    raw=build_center(words,plans)
    # Include the parent prior to measurement substitution: contractions
    # need not look like a literal clearing of an individual wire.
    choices=[(oldrow['score_proxy'],parent,old,oldrow,{})]
    for name,src in [(parent,old),('INV-021_unerased',raw),*sources]:
        c,s=ContractionCompiler(src).run()
        row=cost_proxy(c,c.ops,margin)
        ops,collection=collect(c)
        d=Circuit();d.used=c.used.copy();d.ops=ops
        row2=cost_proxy(d,ops,margin)
        if row2['score_proxy']<row['score_proxy']:
            c=d;row=row2;s=dict(s,**collection)
        choices.append((row['score_proxy'],name,c,row,s))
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
