"""INV-072: exact common-factor fusion of commuting nonlinear gates.
No reachable-state assumption. Conditional scope, measurement and unknown
operations are barriers. Gate order is changed only under a read/write proof.
"""
import argparse, hashlib, json, re
from collections import Counter
from pathlib import Path
import kickmix as km

def parse(s):
    t=s.split('#',1)[0].split()
    if not t:return '',(),None
    cond=t[-1] if 'if' in t else None
    return t[0],tuple(int(x[1:]) for x in t if re.fullmatch(r'q\d+',x)),cond

def rw(s):
    op,q,c=parse(s)
    if op in ('Z','CZ','CCZ','Z_POW','S','S_DAG','T','T_DAG','NEG'):return set(q),set()
    if op=='X':return set(),set(q)
    if op in ('CX','CCX'):return set(q[:-1]),{q[-1]}
    if op=='SWAP':return set(q),set(q)
    if op=='CSWAP':return set(q),set(q[1:])
    return None

def commute(a,b):
    x,y=rw(a),rw(b)
    if x is None or y is None:return False
    r,w=x;s,v=y
    return not (w&(s|v) or v&(r|w))

def gate(op,q,c):
    return op+' '+' '.join('q'+str(k) for k in q)+(' if '+c if c else '')

def pair(a,b):
    op,x,c=parse(a);o,y,d=parse(b)
    if op!=o or c!=d or op not in ('CCX','CCZ') or len(x)!=3 or len(y)!=3:return None
    if len(set(x))!=3 or len(set(y))!=3:return None
    if op=='CCX':
        A,B=set(x[:2]),set(y[:2])
        if A==B and x[2]==y[2]:return []
        if A==B:
            u,v=x[2],y[2]
            return [gate('CX',(u,v),c),a,gate('CX',(u,v),c)]
        if x[2]!=y[2] or len(A&B)!=1:return None
        k=next(iter(A&B));u=next(iter(A-B));v=next(iter(B-A))
        return [gate('CX',(u,v),c),gate('CCX',(k,v,x[2]),c),gate('CX',(u,v),c)]
    A,B=set(x),set(y)
    if A==B:return []
    if len(A&B)!=2:return None
    u=next(iter(A-B));v=next(iter(B-A));k,l=sorted(A&B)
    return [gate('CX',(u,v),c),gate('CCZ',(k,l,v),c),gate('CX',(u,v),c)]

def eval_block(lines,state,active):
    w=state;phase=0
    for s in lines:
        op,q,c=parse(s)
        if c and not active:continue
        if op=='CCZ':phase^=int(all(w>>k&1 for k in q))
        elif op in ('CX','CCX'):
            if all(w>>k&1 for k in q[:-1]):w^=1<<q[-1]
        else:raise ValueError(s)
    return w,phase

def certify(a,b,new):
    qs=sorted(set(parse(a)[1]+parse(b)[1]))
    for x in range(1<<len(qs)):
        w=sum(((x>>i)&1)<<k for i,k in enumerate(qs))
        for active in (False,True):
            assert eval_block([a,b],w,active)==eval_block(new,w,active)

def optimize(lines,window):
    out=list(lines);counts=Counter()
    # a ... b => a b ... if b commutes with every intervening gate.
    # Alternative: move a right if it commutes with every intervening gate.
    # Full classical-label barriers prevent moving across writes/scopes.
    while True:
        changed=False
        for i,a in enumerate(out):
            if parse(a)[0] not in ('CCX','CCZ'):continue
            move_a=True
            for j in range(i+1,min(len(out),i+window+1)):
                b=out[j]
                if rw(b) is None:break
                p=pair(a,b)
                if p is not None:
                    counts['algebraic_pairs']+=1
                    mid=out[i+1:j]
                    left=all(commute(b,m) for m in mid)
                    if left or move_a:
                        certify(a,b,p)
                        out[i:j+1]=p+mid if left else mid+p
                        counts['pairs_fused']+=1
                        counts['charged_removed']+=2-sum(parse(s)[0] in ('CCX','CCZ') for s in p)
                        changed=True;break
                move_a=move_a and commute(a,b)
            if changed:break
        if not changed:break
    return out,dict(counts)

def tests():
    examples=[
      (['CCX q0 q1 q2','CCX q0 q3 q2'],1),
      (['CCX q0 q1 q2','CCX q1 q0 q3'],1),
      (['CCZ q0 q1 q2','CCZ q0 q1 q3'],1),
      (['CCX q0 q1 q2','CCX q1 q0 q2'],2),
      (['CCX q0 q1 q2 if b0','Z q4','CCX q0 q3 q2 if b0'],1),
      (['CCX q0 q1 q2','HMR q4 b0','CCX q0 q3 q2'],0),
      (['CCX q0 q1 q2','CCX q0 q3 q2 if b0'],0),
      (['CCX q0 q1 q2','X q0','CCX q0 q3 q2'],0)]
    for ls,n in examples:
        _,c=optimize(ls,32)
        assert c.get('charged_removed',0)==n,(ls,c,n)
    return len(examples)

def main():
    p=argparse.ArgumentParser();p.add_argument('baseline');p.add_argument('out');p.add_argument('--window',type=int,default=32);a=p.parse_args()
    checks=tests();out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    b=km.Circuit.from_file(a.baseline,format='kmb');b.to_file(str(out/'baseline.kmx'),format='kmx')
    ls=(out/'baseline.kmx').read_text().splitlines();new,c=optimize(ls,a.window)
    (out/'invsqrt.kmx').write_text('\n'.join(new)+'\n')
    k=km.Circuit.from_file(str(out/'invsqrt.kmx'),format='kmx');k.to_file(str(out/'invsqrt.kmb'),format='kmb')
    def stats(x):
        s=x.operation_statistics()
        return dict(Q=x.num_qubits,ops=len(x),static_toffoli=s.num_toffoli_like,T=s.num_t_like,R=s.num_z_pow(min_clifford_hierarchy_level=4))
    receipt=dict(window=a.window,unit_tests=checks,counts=c,baseline=stats(b),candidate=stats(k),candidate_sha256=hashlib.sha256((out/'invsqrt.kmb').read_bytes()).hexdigest())
    (out/'factor.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt),flush=True)
if __name__=='__main__':main()
