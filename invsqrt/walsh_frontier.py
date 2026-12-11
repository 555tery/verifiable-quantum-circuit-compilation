"""Deterministic Walsh phase synthesis and certified L1 pruning.
Local numerical phase check; not the official competition verifier.
"""
from math import isqrt
from functools import lru_cache
from collections import defaultdict
import argparse, json, hashlib
import numpy as np
from prefix_circuit import Circuit, W, N, D, U
S=1<<48
M=1<<W

def samples():
    return np.fromiter((0 if x==0 else isqrt(S*S//x) for x in range(M)),dtype=np.int64,count=M)

def fwht(v):
    v=v.copy(); h=1
    while h<len(v):
        u=v.reshape(-1,2*h);a=u[:,:h].copy();b=u[:,h:].copy()
        u[:,:h]=a+b;u[:,h:]=a-b;h*=2
    return v

def terms(F,a,m,margin=95):
    L=1<<m;b=a+L-1
    v=fwht(F[a:a+L]);mag=np.abs(v)
    # Floor error <=1/S. Rounding each retained coefficient to U adds
    # <=L/(2U). Reserve integral S-units, conservatively.
    slack=1+(L+131071)//131072
    budget=L*max(0,int(F[b])//D*margin//100-slack)
    ix=np.argsort(mag,kind='stable');tail=np.cumsum(mag[ix],dtype=np.int64)
    k=int(np.searchsorted(tail,budget,side='right'))
    keep=ix[k:];shift=m-16
    def to64(t):
        t=int(t)
        return (t<<(-shift)) if shift<=0 else ((t+(1<<(shift-1)))>>shift)
    cs={int(i):to64(v[i]) for i in keep if v[i]}
    return cs,int(tail[k-1]) if k else 0,budget

def plan(F,penalty,margin):
    # Optimal for additive retained-support + block penalty objective,
    # within this L1 pruning construction, not for compiled gate cost.
    def walk(a,m):
        if a>N:return 0,[]
        cs,tail,budget=terms(F,a,m,margin);c=len(cs)+penalty
        if m==0 or c<=2*(1+penalty) and a+(1<<m)-1<=N:
            return c,[(a,m,cs,tail,budget)]
        left=walk(a,m-1);right=walk(a+(1<<(m-1)),m-1)
        if left[0]+right[0]<c:return left[0]+right[0],left[1]+right[1]
        return c,[(a,m,cs,tail,budget)]
    return [v for j in range(W) for v in walk(1<<j,j)[1]]

def check(F,blocks):
    # Integer reconstruction mod 2^64. Final relative error check float64.
    phase=np.zeros(M,dtype=np.uint64)
    for a,m,cs,tail,budget in blocks:
        L=1<<m;assert tail<=budget
        arr=np.zeros(L,dtype=np.uint64)
        for k,v in cs.items():arr[k]=v%U
        phase[a:a+L]=fwht(arr)
    x=np.arange(1,N+1,dtype=np.float64);target=1/np.sqrt(x)
    err=np.abs(phase[1:N+1].astype(np.float64)/U-target);err=np.minimum(err,1-err)
    ratio=err*D/target;i=int(np.argmax(ratio))
    return {'valid_inputs':N,'bad':int(np.count_nonzero(ratio>1)),'max_ratio':float(ratio[i]),'worst_x':i+1}

# Shared prefix forest: compute a group's prefix, then traverse up to
# seven further bits using one clean ancilla per depth.
class Node:
    def __init__(self,p=0,d=0):self.p=p;self.d=d;self.child={};self.leaf=None
    def insert(self,block):
        a,m,*_=block;node=self
        for i in range(W-1,m-1,-1):
            bit=(a>>i)&1
            if bit not in node.child:node.child[bit]=Node(2*node.p+bit,node.d+1)
            node=node.child[bit]
        assert node.leaf is None;node.leaf=block
    def stats(self):
        sub=[x.stats() for x in self.child.values()]
        return (max((h+1 for h,e in sub),default=0),sum(e+1 for h,e in sub))

@lru_cache(None)
def prefix_ccx(d):
    c=Circuit();c.and_compute(list(range(d)),W,list(range(W+1,30)))
    return 2*c.summary()['CCX']

def groups(root):
    def opt(node):
        h,e=node.stats()
        children=[opt(ch) for ch in node.child.values()]
        split=(sum(c for c,_ in children),[g for _,gs in children for g in gs]) if children else (float('inf'),[])
        if node.d and h<=7:
            joined=(prefix_ccx(node.d)+2*e,[node])
            if joined[0]<=split[0]:return joined
        return split
    return opt(root)

def compile_walsh(blocks):
    root=Node()
    for block in blocks:root.insert(block)
    cost,forest=groups(root);c=Circuit();glob=defaultdict(int);receipts=[]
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
        start=len(c.ops);c.and_compute(list(range(m,W)),W,list(range(W+1,30)));pre=c.ops[start:]
        visit(g,W);c.ops.extend(reversed(pre))
        for i in reversed(neg):c.add('X',i)
    for k,v in sorted(glob.items()):
        if not v%U:continue
        bits=[i for i in range(W) if k>>i&1];q=bits[0]
        for i in bits[1:]:c.add('CX',i,q)
        rot(q,v,'global',0,W,k)
        for i in reversed(bits[1:]):c.add('CX',i,q)
    assert c.summary()['CCX']==cost
    return c,receipts,len(forest)

def symbolic_check(c,receipts):
    initial=[frozenset([(1<<i,0)]) for i in range(W)]
    state=initial+[frozenset()]*(30-W);one=frozenset([(0,0)]);it=iter(receipts)
    def mul(a,b):
        out=set()
        for p,q in a:
            for r,s in b:
                z=(p|r,q|s)
                if not z[0]&z[1]:out.symmetric_difference_update([z])
        return frozenset(out)
    for op,*v in c.ops:
        if op=='X':
            q=v[0];neg=frozenset([(0,1<<q)])
            if q<W and state[q]==initial[q]:state[q]=neg
            elif q<W and state[q]==neg:state[q]=initial[q]
            else:state[q]^=one
        elif op=='CX':state[v[1]]^=state[v[0]]
        elif op=='CCX':state[v[2]]^=mul(state[v[0]],state[v[1]])
        elif op=='Z_POW':
            kind,a,m,k,value=next(it);assert value==v[1]
            expected=frozenset((1<<i,0) for i in range(W) if k>>i&1)
            if kind=='local':expected^=frozenset([(a,(((1<<W)-1)^((1<<m)-1))^a)])
            assert state[v[0]]==expected,(kind,a,m,k,state[v[0]],expected)
        else:raise ValueError(op)
    assert next(it,None) is None and state[:W]==initial and not any(state[W:])
    return True

def parseval_bound(F,blocks):
    """Necessary support size for real (not merely circular) approximation.
    Count only complete valid blocks. All calculations are exact integers."""
    lower=full=retained=0
    for a,m,cs,*_ in blocks:
        L=1<<m
        if a+L-1>N:continue
        full+=1;retained+=len(cs)
        mag=np.sort(np.abs(fwht(F[a:a+L])))
        delta=(int(F[a])+D)//D+1;budget=(L*delta)**2
        total=k=0
        for v in mag:
            v=int(v);total+=v*v
            if total>budget:break
            k+=1
        lower+=L-k
    return {'full_blocks':full,'parseval_support_lower_bound':lower,'retained_on_full_blocks':retained}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--penalties',default='4,16,64,256');p.add_argument('--margin',type=int,default=95);p.add_argument('--out',default='walsh.kmx');args=p.parse_args()
    assert 1<=args.margin<=100
    F=samples()
    for i,penalty in enumerate(map(int,args.penalties.split(','))):
        b=plan(F,penalty,args.margin);c,r,g=compile_walsh(b);assert symbolic_check(c,r)
        result=check(F,b);assert result['bad']==0
        row={'penalty':penalty,**c.summary(),'rotations':len(r),'groups':g,'blocks':len(b),**result,'non_clifford_rotations':sum(v[-1]%(U//4)!=0 for v in r)}
        if i==0:
            row.update(parseval_bound(F,b));c.save(args.out);row['sha256']=hashlib.sha256(open(args.out,'rb').read()).hexdigest()
        print(json.dumps(row),flush=True)
