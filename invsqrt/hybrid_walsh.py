"""INV-013: hybrid XOR/AND parity phase synthesis, exact modulo 2^64."""
from slack_walsh import *

def choose_blocks(F):
    old=initial_partition(F)
    base,_=resources(F,old)
    best=old;best_row=base
    lower=slack(F,old)
    for factor,prune in [(Fraction(1),False),(Fraction(1,2),True),(Fraction(1),True),(Fraction(2),True),(Fraction(4),True)]:
        bs=[refine(F,b,lower*factor,prune=prune) for b in old]
        row,_=resources(F,bs)
        if row['score_proxy']<best_row['score_proxy']:best,best_row=bs,row
    return best

def representation(blocks,direct):
    # For p=parity(k), P=prefix flag, c P(1-2p)
    # equals c(P xor p)-cp OR cP-2cPp.
    local={};glob=defaultdict(int);count=0
    for a,m,cs,*_ in blocks:
        const=cs.get(0,0)
        terms=[]
        for k,v in sorted(cs.items()):
            if not k or not v%U:continue
            if k in direct:
                const+=v
                if (-2*v)%U:
                    terms.append(('and',k,(-2*v)%U));count+=1
            else:
                terms.append(('xor',k,v%U));glob[k]-=v
        if const%U:terms.append(('xor',0,const%U))
        local[a,m]=terms
    glob={k:v%U for k,v in glob.items() if v%U}
    return local,glob,count

def exact_coefficients(blocks,local,glob,direct):
    # Coefficient identities in the Boolean phase ring modulo U.
    expected_global=defaultdict(int)
    for a,m,cs,*_ in blocks:
        orig={k:v%U for k,v in cs.items() if v%U}
        terms=local[a,m];constant=sum(v for kind,k,v in terms if kind=='xor')
        assert constant%U==sum(orig.values())%U
        actual=defaultdict(int)
        for kind,k,v in terms:
            if k:
                if kind=='and':actual[k]+=v
                else:
                    actual[k]-=2*v
                    expected_global[k]-=v
        assert {k:v%U for k,v in actual.items() if v%U}=={k:(-2*v)%U for k,v in orig.items() if k and (-2*v)%U}
    assert glob=={k:v%U for k,v in expected_global.items() if v%U}

def compile_hybrid(blocks,Q,forest,cost,local,glob,and_count):
    c=Circuit();receipts=[];work=Q-1
    def rot(q,v,kind,a,m,k):
        if v%U:
            c.ops.append(('Z_POW',q,v%U));receipts.append((kind,a,m,k,v%U))
    def parity(bits):
        q=bits[0]
        for i in bits[1:]:c.add('CX',i,q)
        return q
    def undo(bits,q):
        for i in reversed(bits[1:]):c.add('CX',i,q)
    def visit(node,flag):
        if node.leaf:
            a,m,*_=node.leaf
            for kind,k,v in local[a,m]:
                bits=[i for i in range(m) if k>>i&1]
                if kind=='and':
                    assert work>flag and bits
                    q=parity(bits)
                    c.add('CCX',flag,q,work);rot(work,v,kind,a,m,k)
                    c.add('CCX',flag,q,work);undo(bits,q)
                else:
                    for i in bits:c.add('CX',i,flag)
                    rot(flag,v,kind,a,m,k)
                    for i in reversed(bits):c.add('CX',i,flag)
        for bit,ch in sorted(node.child.items()):
            i=W-ch.d
            if not bit:c.add('X',i)
            c.add('CCX',flag,i,flag+1);visit(ch,flag+1);c.add('CCX',flag,i,flag+1)
            if not bit:c.add('X',i)
    for g in forest:
        m=W-g.d;a=g.p<<m;neg=[i for i in range(m,W) if not a>>i&1]
        for i in neg:c.add('X',i)
        start=len(c.ops);prefix(c,list(range(m,W)),Q-int(and_count>0));pre=c.ops[start:]
        visit(g,W);c.ops.extend(reversed(pre))
        for i in reversed(neg):c.add('X',i)
    for k,v in sorted(glob.items()):
        bits=[i for i in range(W) if k>>i&1]
        q=parity(bits);rot(q,v,'global',0,W,k);undo(bits,q)
    assert c.summary()['CCX']==cost+2*and_count and c.summary()['qubits']<=Q
    return c,receipts

def verify_symbolic(c,receipts):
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
            p=frozenset((1<<i,0) for i in range(W) if k>>i&1)
            P=frozenset([(a,(((1<<W)-1)^((1<<m)-1))^a)])
            expected=mul(P,p) if kind=='and' else (P^p if kind=='xor' else p)
            assert state[v[0]]==expected
        else:raise ValueError(op)
    assert next(it,None) is None and state[:W]==initial and not any(state[W:])
    return True

def build(F):
    blocks=choose_blocks(F)
    stats=check(F,blocks);assert stats['bad']==0
    lower=slack(F,blocks);assert lower>0
    freq=defaultdict(int);root=Node()
    for b in blocks:
        root.insert(b)
        for k,v in b[2].items():
            if k and v%U:freq[k]+=1
    best=None;history=[]
    for threshold in (0,1,2,3,4,5,8,16):
        direct={k for k,n in freq.items() if n<=threshold}
        local,glob,n=representation(blocks,direct)
        exact_coefficients(blocks,local,glob,direct)
        angles=[v for ts in local.values() for _,k,v in ts]+list(glob.values())
        R=sum(v%(U//8)!=0 for v in angles)
        T=sum(v%(U//4)!=0 and v%(U//8)==0 for v in angles)
        price=(.56*log2(R/(pi*float(lower)))+5.3) if R else 0
        for Q in range(W+2+int(n>0),31):
            ccx,forest=forest_for(root,Q-int(n>0))
            score=Q*(ccx+2*n+(T+R*price)/4)
            row=dict(threshold=threshold,Q=Q,CCX=ccx+2*n,general_rotations=R,t_like=T,rotations_actual=len(angles),direct_terms=n,global_rotations=len(glob),score_proxy=score)
            history.append(row)
            if best is None or score<best[0]:best=(score,row,forest,ccx,local,glob,n)
    _,row,forest,ccx,local,glob,n=best
    c,r=compile_hybrid(blocks,row['Q'],forest,ccx,local,glob,n)
    assert len(r)==row['rotations_actual'] and verify_symbolic(c,r)
    return c,dict(**c.summary(),**stats,selected=row,certified_absolute_slack=float(lower),history=history)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='hybrid.kmx')
    p.add_argument('--receipt',default='hybrid-receipt.json')
    args=p.parse_args()
    c,stats=build(samples())
    c.save(args.out)
    stats['sha256']=hashlib.sha256(open(args.out,'rb').read()).hexdigest()
    with open(args.receipt,'w') as f:json.dump(stats,f,indent=2)
    print(json.dumps(stats),flush=True)
