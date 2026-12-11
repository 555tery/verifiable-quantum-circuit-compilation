"""Independent prefix-Mobius circuit. Deterministic KMX; local exhaustive test.
No external data, measurements, or official rotation pricing."""
from functools import lru_cache
from itertools import combinations
from math import comb, factorial, isqrt
from decimal import Decimal, localcontext
import argparse, json, hashlib
import numpy as np
N=3133452; D=1<<24; U=1<<64; W=22; Q=32
@lru_cache(None)
def f(x): return isqrt((U*U)//x)
def feasible(a,m,d):
    if m<=d: return True
    r=d+1; e=[1]+[0]*r
    for i in range(m):
        for j in range(r,0,-1): e[j]+=e[j-1]*(1<<i)
    b=a+(1<<m)-1
    return 2*D*comb(2*r,r)*factorial(r)*e[r]*b <= 4**r*a**(r+1)
def leaves(d):
    def walk(a,m):
        if a>N:return
        if feasible(a,m,d): yield a,m
        else:
            yield from walk(a,m-1); yield from walk(a+(1<<(m-1)),m-1)
    for j in range(W): yield from walk(1<<j,j)
def coefficients(a,m,d):
    vals={0:f(a)}
    for r in range(1,min(d,m)+1):
        for inds in combinations(range(m),r):
            mask=sum(1<<i for i in inds); s=0; sub=mask
            while True:
                s+=(-1 if (r-sub.bit_count())%2 else 1)*f(a+sub)
                if sub==0:break
                sub=(sub-1)&mask
            vals[mask]=s
    budget=f(a+(1<<m)-1)//(4*D); dropped=0
    for mask,c in sorted(vals.items(),key=lambda z:abs(z[1])):
        if mask and dropped+abs(c)<=budget:
            dropped+=abs(c); del vals[mask]
    return {k:v%U for k,v in vals.items() if v%U}
class Circuit:
    def __init__(self): self.ops=[]; self.rot=[]; self.used=set(range(W))
    def add(self,op,*qs):
        assert len(set(qs))==len(qs); self.used.update(qs); self.ops.append((op,*qs))
    def and_compute(self,controls,out,free):
        if len(controls)==1: self.add('CX',controls[0],out);return
        if len(controls)==2: self.add('CCX',*controls,out);return
        left=controls[:len(controls)//2]; right=controls[len(controls)//2:]
        if len(left)==1: l=left[0]; lf=free
        else:
            l=free[0]; lf=free[1:]; start=len(self.ops); self.and_compute(left,l,lf); lops=self.ops[start:]
        r=lf[0]; start=len(self.ops); self.and_compute(right,r,lf[1:]); rops=self.ops[start:]
        self.add('CCX',l,r,out); self.ops.extend(reversed(rops))
        if len(left)>1:self.ops.extend(reversed(lops))
    def phase(self,q,c,a,m,mask):
        self.ops.append(('Z_POW',q,c)); self.rot.append((a,m,mask,c))
    def block(self,a,m,cs):
        controls=list(range(m,W)); neg=[i for i in controls if not (a>>i)&1]
        for i in neg:self.add('X',i)
        start=len(self.ops); self.and_compute(controls,W,list(range(W+1,Q))); pre=self.ops[start:]
        # Trie of monomials: compute each shared partial product only once.
        trie={}
        for mask,c in cs.items():
            node=trie
            for i in range(m):
                if mask>>i&1: node=node.setdefault(i,{})
            node[-1]=c
        def visit(node,parent,depth,mask):
            if -1 in node:self.phase(parent,node[-1],a,m,mask)
            for i,child in sorted(node.items()):
                if i==-1:continue
                q=W+1+depth
                self.add('CCX',parent,i,q)
                visit(child,q,depth+1,mask|(1<<i))
                self.add('CCX',parent,i,q)
        visit(trie,W,0,0)
        self.ops.extend(reversed(pre))
        for i in reversed(neg):self.add('X',i)
    def summary(self):
        return {'qubits':max(self.used)+1,'CCX':sum(o[0]=='CCX' for o in self.ops),'CX':sum(o[0]=='CX' for o in self.ops),'X':sum(o[0]=='X' for o in self.ops),'rotations':len(self.rot),'operations':len(self.ops)}
    def save(self,path):
        with open(path,'w') as out, localcontext() as ctx:
            ctx.prec=85
            for i in range(W):out.write(f'APPEND_TO_REGISTER q{i} r0\n')
            out.write('REGISTER r0 "x"\n')
            for op,*v in self.ops:
                if op=='Z_POW':
                    angle=format(Decimal(2*v[1])/Decimal(U),'f')
                    if '.' not in angle: angle+='.0'
                    out.write(f'Z_POW q{v[0]} {angle}\n')
                else:out.write(op+' '+' '.join(f'q{i}' for i in v)+'\n')
def build(d):
    circ=Circuit(); n=0
    for a,m in leaves(d):
        circ.block(a,m,coefficients(a,m,d)); n+=1
    return circ,n
def verify(circ):
    # Symbolic replay of the actual reversible gates on all input assignments.
    # State of each wire is an XOR of cubes; every AND is performed by
    # intersecting cubes. For this architecture each wire stays a literal/cube.
    # A cube (ones,zeros) is the Boolean conjunction of these fixed bits.
    initial=[frozenset([(1<<i,0)]) for i in range(W)]
    state=initial+[frozenset()]*(Q-W); phase=np.zeros(N+1,dtype=np.uint64)
    xs=np.arange(N+1,dtype=np.uint32); it=iter(circ.rot)
    one=frozenset([(0,0)])
    def mul(a,b):
        out=set()
        for p,q in a:
            for r,s in b:
                z=(p|r,q|s)
                if not z[0]&z[1]:out.symmetric_difference_update([z])
        return frozenset(out)
    for op,*v in circ.ops:
        if op=='X':
            # simplify input NOT to a negative literal when possible
            old=state[v[0]]
            if v[0]<W and old==initial[v[0]]:state[v[0]]=frozenset([(0,1<<v[0])])
            elif v[0]<W and old==frozenset([(0,1<<v[0])]):state[v[0]]=initial[v[0]]
            else:state[v[0]]=old^one
        elif op=='CX':state[v[1]]^=state[v[0]]
        elif op=='CCX':state[v[2]]^=mul(state[v[0]],state[v[1]])
        elif op=='Z_POW':
            a,m,mask,c=next(it); assert c==v[1]
            fixed=((1<<W)-1)^((1<<m)-1)
            expected=frozenset([(a|mask,fixed^a)])
            assert state[v[0]]==expected,('wrong control',a,m,mask,state[v[0]])
            b=min(N+1,a+(1<<m)); view=phase[a:b]
            active=(xs[a:b]&mask)==mask
            view[active]+=np.uint64(c)
        else:raise ValueError(op)
    assert next(it,None) is None and state[:W]==initial and not any(state[W:])
    x=np.arange(1,N+1,dtype=np.float64); target=1/np.sqrt(x)
    actual=phase[1:].astype(np.float64)/U
    err=np.abs(actual-target); err=np.minimum(err,1-err)
    ratio=err*D/target; i=int(np.argmax(ratio))
    return {'valid_inputs':N,'symbolic_basis_states':1<<W,'bad_phases':int(np.count_nonzero(ratio>1)), 'worst_tolerance_ratio':float(ratio[i]),'worst_x':i+1,'minimum_slack_turns':float(np.min(target/D-err)), 'inputs_restored':True,'scratch_clean':True}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--degrees',default='1,2,3,4');p.add_argument('--out',default='invsqrt.kmx');args=p.parse_args()
    best=None
    for d in map(int,args.degrees.split(',')):
        circ,n=build(d); row={'degree':d,'leaves':n,**circ.summary()}; row['proxy_cost_100T_per_rotation']=row['qubits']*(row['CCX']+25*row['rotations']); print(json.dumps(row),flush=True)
        if best is None or row['proxy_cost_100T_per_rotation']<best[0]: best=(row['proxy_cost_100T_per_rotation'],d,circ)
    _,d,circ=best; result=verify(circ); assert not result['bad_phases'];circ.save(args.out)
    print(json.dumps({'selected_degree':d,**result,'sha256':hashlib.sha256(open(args.out,'rb').read()).hexdigest()}),flush=True)
