"""INV-010: low-qubit Walsh compiler with restored borrowed bits.
All phase coefficients are identical to INV-009. No verifier modifications.
"""
from centered_walsh import *
from functools import lru_cache

@lru_cache(None)
def dirty_choice(n,Q):
    if n<=2:return (int(n==2),0)
    opts=[]
    if Q-n-1>=n-2:opts.append((4*n-8,0))
    for k in range(2,n):
        opts.append((2*dirty_choice(k,Q)[0]+2*dirty_choice(n-k+1,Q)[0],k))
    return min(opts)

def ladder(c,controls,target,work,dirty):
    n=len(controls)
    g=[('CCX',controls[0],controls[1],work[0])]
    for i in range(1,n-2):
        g.append(('CCX',work[i-1],controls[i+1],work[i]))
    last=('CCX',work[-1],controls[-1],target)
    for op in g+[last]+g[::-1]:c.add(*op)
    if dirty:
        for op in g[1:]+[last]+g[:0:-1]:c.add(*op)

def dirty_mcx(c,controls,target,Q):
    n=len(controls)
    assert len(set(controls+[target]))==n+1
    if n<=2:
        c.add('CX' if n==1 else 'CCX',*controls,target);return
    free=[q for q in range(Q) if q not in controls and q!=target]
    cost,k=dirty_choice(n,Q)
    start=len(c.ops)
    if not k:
        assert len(free)>=n-2
        ladder(c,controls,target,free[:n-2],True)
    else:
        assert free
        h=free[0]
        for _ in range(2):
            dirty_mcx(c,controls[:k],h,Q)
            dirty_mcx(c,controls[k:]+[h],target,Q)
    assert sum(o[0]=='CCX' for o in c.ops[start:])==cost

@lru_cache(None)
def clean_choice(n,Q):
    # The prefix is computed into qW. Other scratch wires start at zero.
    opts=[(dirty_choice(n,Q)[0],0)]
    if n>=3 and Q-W-1>=n-2:opts.append((2*n-3,-1))
    if Q>=W+2:
        for k in range(2,n):
            opts.append((2*dirty_choice(k,Q)[0]+dirty_choice(n-k+1,Q)[0],k))
    return min(opts)

def prefix(c,controls,Q):
    n=len(controls)
    cost,k=clean_choice(n,Q)
    start=len(c.ops)
    if k==0:dirty_mcx(c,controls,W,Q)
    elif k==-1:ladder(c,controls,W,list(range(W+1,W+n-1)),False)
    else:
        h=W+1
        dirty_mcx(c,controls[:k],h,Q)
        dirty_mcx(c,controls[k:]+[h],W,Q)
        dirty_mcx(c,controls[:k],h,Q)
    assert sum(o[0]=='CCX' for o in c.ops[start:])==cost

def forest_for(root,Q):
    def opt(node):
        h,e=node.stats()
        kids=[opt(ch) for ch in node.child.values()]
        split=(sum(c for c,_ in kids),[g for _,gs in kids for g in gs]) if kids else (float('inf'),[])
        if node.d and h<=Q-W-1:
            joined=(2*clean_choice(node.d,Q)[0]+2*e,[node])
            if joined[0]<=split[0]:return joined
        return split
    return opt(root)

def compile_low(blocks,Q,forest,cost):
    c=Circuit();glob=defaultdict(int);receipts=[]
    def rot(q,v,kind,a,m,k):
        if v%U:
            c.ops.append(('Z_POW',q,v%U));receipts.append((kind,a,m,k,v%U))
    def visit(node,flag):
        if node.leaf:
            a,m,cs,_,_=node.leaf
            for k,v in sorted(cs.items()):
                bits=[i for i in range(m) if k>>i&1]
                for i in bits:c.add('CX',i,flag)
                rot(flag,v,'local',a,m,k)
                for i in reversed(bits):c.add('CX',i,flag)
                if k:glob[k]-=v
        for bit,ch in sorted(node.child.items()):
            i=W-ch.d
            if not bit:c.add('X',i)
            c.add('CCX',flag,i,flag+1);visit(ch,flag+1);c.add('CCX',flag,i,flag+1)
            if not bit:c.add('X',i)
    for g in forest:
        m=W-g.d;a=g.p<<m;neg=[i for i in range(m,W) if not a>>i&1]
        for i in neg:c.add('X',i)
        start=len(c.ops);prefix(c,list(range(m,W)),Q);pre=c.ops[start:]
        visit(g,W);c.ops.extend(reversed(pre))
        for i in reversed(neg):c.add('X',i)
    for k,v in sorted(glob.items()):
        if not v%U:continue
        bits=[i for i in range(W) if k>>i&1];q=bits[0]
        for i in bits[1:]:c.add('CX',i,q)
        rot(q,v,'global',0,W,k)
        for i in reversed(bits[1:]):c.add('CX',i,q)
    assert c.summary()['CCX']==cost and c.summary()['qubits']<=Q
    return c,receipts

def build_low(F):
    blocks=[]
    for a,m,cs,tail,budget in plan(F,4,95):
        new,_=centered_terms(F,a,m,(cs,tail,budget),98,3)
        blocks.append((a,m,new,0,0))
    stats=check(F,blocks);assert stats['bad']==0
    root=Node();glob=defaultdict(int);local=0
    for block in blocks:
        root.insert(block)
        for k,v in block[2].items():
            if v%U:local+=1
            if k:glob[k]-=v
    rotations=local+sum(v%U!=0 for v in glob.values())
    # Choose the qubit/CCX tradeoff with an explicitly labeled proxy:
    # official Walsh receipt had 8.28054 Toffoli-equivalent per rotation.
    # No claim of an exact new score until independently verified.
    rows=[];best=None
    for Q in range(W+2,31):
        cost,forest=forest_for(root,Q)
        proxy=Q*(cost+8.28*rotations)
        rows.append(dict(Q=Q,CCX=cost,rotations=rotations,groups=len(forest),proxy=proxy))
        if best is None or proxy<best[0]:best=(proxy,Q,cost,forest)
    _,Q,cost,forest=best
    c,r=compile_low(blocks,Q,forest,cost)
    assert len(r)==rotations and symbolic_check(c,r)
    # Exact phase receipt multiset equality to original compiler.
    orig,old,_=compile_walsh(blocks)
    assert sorted(r)==sorted(old)
    return c,dict(**c.summary(),**stats,rotations_actual=len(r),baseline_CCX=orig.summary()['CCX'],baseline_Q=orig.summary()['qubits'],chosen_budget=Q,tradeoff=rows)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='lowqubit.kmx')
    p.add_argument('--receipt',default='lowqubit-receipt.json')
    args=p.parse_args()
    c,stats=build_low(samples())
    c.save(args.out)
    stats['sha256']=hashlib.sha256(open(args.out,'rb').read()).hexdigest()
    with open(args.receipt,'w') as f:json.dump(stats,f,indent=2)
    print(json.dumps(stats),flush=True)
