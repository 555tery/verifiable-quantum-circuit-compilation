"""Reversible power-of-four normalization, exact on all 22-bit inputs.
Component only: not an inverse-square-root phasing submission.
"""
from functools import lru_cache
from pathlib import Path
import argparse, json
import numpy as np
W=22
SHIFTS=(16,8,4,2)

class Normalizer:
    def __init__(self, extra=0):
        self.q=W+len(SHIFTS)+extra
        self.ops=[]
    def add(self,*op):
        assert len(set(op[1:]))==len(op)-1
        self.ops.append(op)
    @lru_cache(None)
    def cost(self,n,k):
        if n<=2:return (int(n==2),'base',0)
        if self.q-n-1>=n-2:best=(4*n-8,'dirty',0)
        else:
            a=n//2
            best=(2*self.cost(a,0)[0]+2*self.cost(n-a+1,0)[0],'split',a)
        if k:
            for a in range(2,n):
                alt=(2*self.cost(a,k-1)[0]+self.cost(n-a+1,k-1)[0],'clean',a)
                if alt[0]<best[0]:best=alt
        return best
    def mcx(self,c,t,clean=()):
        n=len(c); assert len(set([*c,t,*clean]))==n+1+len(clean)
        _,mode,a=self.cost(n,len(clean))
        if mode=='base':self.add(('X','CX','CCX')[n],*c,t);return
        if mode=='dirty':
            dirty=[i for i in range(self.q) if i not in (*c,t)][:n-2]
            assert len(dirty)==n-2
            ladder=[('CCX',c[0],c[1],dirty[0])]+[('CCX',dirty[i-1],c[i+1],dirty[i]) for i in range(1,n-2)]
            last=('CCX',dirty[-1],c[-1],t)
            self.ops+=ladder+[last]+ladder[::-1]+ladder[1:]+[last]+ladder[1:][::-1]
        elif mode=='clean':
            b=clean[0];rest=clean[1:]
            start=len(self.ops);self.mcx(c[:a],b,rest);prefix=self.ops[start:]
            self.mcx([*c[a:],b],t,rest);self.ops+=prefix[::-1]
        else:
            b=next(i for i in range(self.q) if i not in (*c,t))
            start=len(self.ops);self.mcx(c[:a],b);left=self.ops[start:]
            start=len(self.ops);self.mcx([*c[a:],b],t);right=self.ops[start:]
            self.ops+=left[::-1]+right[::-1]
    def fredkin(self,c,a,b):
        self.add('CX',a,b);self.add('CCX',c,b,a);self.add('CX',a,b)
    def build(self):
        for i,s in enumerate(SHIFTS):
            t=W+i; c=list(range(W-s,W));clean=tuple(range(t+1,self.q))
            for a in c:self.add('X',a)
            self.mcx(c,t,clean)
            for a in reversed(c):self.add('X',a)
            # Descending swaps are enough on the promised top-s-zero subspace.
            for a in range(W-s-1,-1,-1):self.fredkin(t,a,a+s)
        return self
    def stats(self):
        return dict(qubits=self.q,forward_ccx=sum(o[0]=='CCX' for o in self.ops),roundtrip_ccx=2*sum(o[0]=='CCX' for o in self.ops),forward_cx=sum(o[0]=='CX' for o in self.ops),forward_x=sum(o[0]=='X' for o in self.ops))
    def save(self,path):
        with open(path,'w') as f:
            for i in range(W):f.write(f'APPEND_TO_REGISTER q{i} r0\n')
            f.write('REGISTER r0 "x"\n')
            for i in range(W,W+4):f.write(f'APPEND_TO_REGISTER q{i} r1\n')
            f.write('REGISTER r1 "shift_rev"\n')
            for op,*c in self.ops:f.write(op+' '+' '.join(f'q{i}' for i in c)+'\n')

def check(n):
    size=1<<W; x=np.arange(size,dtype=np.uint32); mask=(1<<size)-1
    def pack(a):return int.from_bytes(np.packbits(a,bitorder='little').tobytes(),'little')
    wires=[pack((x>>i)&1) for i in range(W)]+[0]*(n.q-W)
    before=wires.copy()
    def replay(ops):
        for op,*a in ops:
            if op=='X':wires[a[0]]^=mask
            elif op=='CX':wires[a[1]]^=wires[a[0]]
            else:wires[a[2]]^=wires[a[0]]&wires[a[1]]
    replay(n.ops)
    expected=x.copy(); flags=[]
    for s in SHIFTS:
        flag=expected>>(W-s)==0;flags.append(pack(flag));expected=np.where(flag,expected<<s,expected)
    for i in range(W):assert wires[i]==pack((expected>>i)&1)
    assert wires[W:W+4]==flags and not any(wires[W+4:])
    assert np.all(expected[1:]>=1<<(W-2)) and np.all(expected[1:]<1<<W)
    replay(reversed(n.ops));assert wires==before
    return dict(tested_basis_states=size,normalization_correct=True,restored=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,default=Path('pair_normalizer.kmx'));a=p.parse_args()
    candidates=[]
    for extra in range(5):
        n=Normalizer(extra).build();row={**n.stats(),**check(n)};print(json.dumps(row),flush=True);candidates.append(n)
    candidates[0].save(a.out)
