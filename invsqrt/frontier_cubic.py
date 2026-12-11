"""INV-074: cubic phase resynthesis under affine interleavings.
All identities certified as Boolean ANF and exact final affine map.
No measurement or non-sign rotation is crossed.
"""
import argparse,hashlib,json,re
from collections import Counter
from pathlib import Path
import kickmix as km
from frontier_collapse import mul,affine_synth,parse as parse_affine,symbolic
OPS={'X':1,'CX':2,'SWAP':2,'Z':1,'CZ':2,'CCZ':3,'NEG':0}
def parse(s):
    t=s.split('#',1)[0].split()
    if not t or t[0] not in OPS:return None
    c=''
    if 'if' in t:
        j=t.index('if')
        if len(t)!=j+2:return None
        c=' if '+t[-1];t=t[:j]
    if len(t)!=OPS[t[0]]+1 or any(not re.fullmatch(r'q\d+',a) for a in t[1:]):return None
    q=tuple(int(a[1:]) for a in t[1:])
    if len(set(q))!=len(q):return None
    return t[0],q,c
def gate(op,q,c):return ' '.join([op]+['q'+str(k) for k in q])+c
def model(ops,qs):
    w={q:{1<<i} for i,q in enumerate(qs)};p=set()
    for op,a,_ in ops:
        if op=='X':w[a[0]]^={0}
        elif op=='CX':w[a[1]]^=w[a[0]]
        elif op=='SWAP':w[a[0]],w[a[1]]=w[a[1]],w[a[0]]
        else:
            f={0}
            for q in a:f=mul(f,w[q])
            p^=f
    return w,p
def single_cubic(P,n):
    if not P:return []
    pivot=min(P);i,j,k=[a for a in range(n) if pivot>>a&1]
    def coef(a,b,c):
        return len({a,b,c})==3 and ((1<<a)|(1<<b)|(1<<c)) in P
    U=[{1<<l for l in range(n) if coef(l,j,k)},
       {1<<l for l in range(n) if coef(i,l,k)},
       {1<<l for l in range(n) if coef(i,j,l)}]
    f=mul(mul(U[0],U[1]),U[2])
    if {a for a in f if a.bit_count()==3}!=P:return None
    return U
def synth(ops,qs):
    w,p=model(ops,qs);n=len(qs);c=ops[0][2]
    P={a for a in p if a.bit_count()==3}
    if any(a.bit_count()>3 for a in p):return None
    U=single_cubic(P,n)
    if U is None:return None
    rep=[]
    if U:
        # Extend the three independent linear forms to an invertible frame.
        rows=[];basis={}
        def add(f):
            v=sum(f)
            while v:
                k=v.bit_length()-1
                if k not in basis:basis[k]=v;rows.append(f);return
                v^=basis[k]
        for f in U:add(f)
        assert len(rows)==3
        for i in range(n):add({1<<i})
        assert len(rows)==n
        pre=affine_synth(dict(zip(qs,rows)),qs,c)
        # Reverse affine circuit exactly (X/CX/SWAP are involutions).
        rep+=pre+[gate('CCZ',qs[:3],c)]+pre[::-1]
        p=p^mul(mul(U[0],U[1]),U[2])
    assert all(a.bit_count()<=2 for a in p)
    for a in sorted(p):
        wires=[qs[i] for i in range(n) if a>>i&1]
        rep.append(gate(['NEG','Z','CZ'][len(wires)],wires,c))
    rep+=affine_synth(w,qs,c)
    assert model([parse(s) for s in rep],qs)==model(ops,qs)
    return rep
def optimize(lines,limit,span=128):
    out=list(lines);i=0;counts=Counter()
    while i<len(out):
        a=parse(out[i])
        if a is None or a[0]!='CCZ':i+=1;continue
        ops=[a];nc=1;changed=False
        for j in range(i+1,min(len(out),i+span+1)):
            b=parse(out[j])
            if b is None or b[2]!=a[2]:break
            ops.append(b)
            if b[0]!='CCZ':continue
            nc+=1;counts['windows_examined']+=1
            qs=sorted(set(q for _,rr,_ in ops for q in rr))
            rep=synth(ops,qs)
            if rep is not None:
                after=sum(parse(s)[0]=='CCZ' for s in rep)
                if after<nc:
                    counts['windows_rewritten']+=1;counts['charged_removed']+=nc-after
                    out[i:j+1]=rep;i=max(0,i-span);changed=True;break
            if nc>=limit:break
        if not changed:i+=1
    return out,dict(counts)
def tests():
    ex=[
     (['CCZ q0 q1 q2','CX q3 q2','CCZ q0 q1 q2'],1),
     (['CCZ q0 q1 q2','X q2','CCZ q0 q1 q2'],2),
     (['CCZ q0 q1 q2','CCZ q0 q1 q3'],1),
     (['CCZ q0 q1 q2','CCZ q3 q4 q5'],0),
     (['CCZ q0 q1 q2','HMR q4 b0','CCZ q0 q1 q2'],0),
     (['CCZ q0 q1 q2 if b0','X q2 if b0','CCZ q0 q1 q2 if b0'],2),
     (['CCZ q0 q1 q2','CZ q1 q2','CCZ q0 q1 q2'],2)]
    for ls,n in ex:
        _,c=optimize(ls,4)
        assert c.get('charged_removed',0)==n,(ls,c,n)
    # Exhaust triples of all linear forms on four variables.
    count=0
    for a in range(1,16):
      for b in range(1,16):
       for c in range(1,16):
        forms=[{1<<i for i in range(4) if x>>i&1} for x in (a,b,c)]
        P={v for v in mul(mul(*forms[:2]),forms[2]) if v.bit_count()==3}
        if P:assert single_cubic(P,4) is not None
        count+=1
    return len(ex)+count
def main():
    p=argparse.ArgumentParser();p.add_argument('baseline');p.add_argument('out');p.add_argument('--limit',type=int,default=4);a=p.parse_args()
    checks=tests();out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    b=km.Circuit.from_file(a.baseline,format='kmb');b.to_file(str(out/'baseline.kmx'),format='kmx')
    ls=(out/'baseline.kmx').read_text().splitlines();new,c=optimize(ls,a.limit)
    (out/'invsqrt.kmx').write_text('\n'.join(new)+'\n')
    k=km.Circuit.from_file(str(out/'invsqrt.kmx'),format='kmx');k.to_file(str(out/'invsqrt.kmb'),format='kmb')
    def stats(x):
        s=x.operation_statistics()
        return dict(Q=x.num_qubits,ops=len(x),static_toffoli=s.num_toffoli_like,T=s.num_t_like,R=s.num_z_pow(min_clifford_hierarchy_level=4))
    receipt=dict(limit=a.limit,unit_tests=checks,counts=c,baseline=stats(b),candidate=stats(k),candidate_sha256=hashlib.sha256((out/'invsqrt.kmb').read_bytes()).hexdigest())
    (out/'cubic.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt),flush=True)
if __name__=='__main__':main()
