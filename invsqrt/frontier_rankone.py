"""INV-073: exact single-Toffoli resynthesis of nonlinear windows."""
import argparse,hashlib,json
from collections import Counter
from pathlib import Path
import kickmix as km
from frontier_collapse import parse,mul,symbolic,affine_synth,LINEAR,NONLINEAR

def dot(a,b):return (a&b).bit_count()%2
def invert(rows):
    n=len(rows);a=list(rows);b=[1<<i for i in range(n)]
    for j in range(n):
        k=next((k for k in range(j,n) if a[k]>>j&1),None)
        if k is None:return None
        a[j],a[k]=a[k],a[j];b[j],b[k]=b[k],b[j]
        for k in range(n):
            if k!=j and a[k]>>j&1:a[k]^=a[j];b[k]^=b[j]
    return b
def anf(rows,qs,constants=0):
    return {q:({1<<j for j in range(len(qs)) if rows[i]>>j&1}|({0} if constants>>i&1 else set())) for i,q in enumerate(qs)}
def lin(mask):return {1<<j for j in range(mask.bit_length()) if mask>>j&1}
def synth(w,qs,cond):
    n=len(qs)
    if any(v.bit_count()>2 for f in w.values() for v in f):return None
    h=[{v for v in w[q] if v.bit_count()==2} for q in qs]
    nonzero=[x for x in h if x]
    if not nonzero:return affine_synth(w,qs,cond)
    Q=nonzero[0]
    if any(x!=Q for x in nonzero):return None
    # Alternating polar matrix of Q. A product of linear forms has rank 2.
    M=[0]*n
    for v in Q:
        a=v&-v;b=v^a;i=a.bit_length()-1;j=b.bit_length()-1
        M[i]^=b;M[j]^=a
    i,j=next((i,j) for i in range(n) for j in range(i+1,n) if M[i]>>j&1)
    u,v=M[i],M[j]
    prod=mul(lin(u),lin(v))
    if {a for a in prod if a.bit_count()==2}!=Q:return None
    d=sum(1<<i for i,x in enumerate(h) if x)
    affine={q:w[q]^(prod if d>>i&1 else set()) for i,q in enumerate(qs)}
    A=[sum(z for z in affine[q] if z) for q in qs]
    I=invert(A)
    if I is None:return None
    e=sum(dot(row,d)<<i for i,row in enumerate(I))
    if not e or dot(u,e) or dot(v,e):return None
    # Extend controls to a basis of e-annihilating forms, then append
    # one target coordinate not annihilating e.
    rows=[u,v];basis={}
    def add(x):
        while x:
            k=x.bit_length()-1
            if k not in basis:basis[k]=x;return True
            x^=basis[k]
        return False
    assert add(u) and add(v)
    p=(e&-e).bit_length()-1
    for k in range(n):
        if k==p:continue
        row=(1<<k)^((1<<p) if e>>k&1 else 0)
        if add(row):rows.append(row)
    assert len(rows)==n-1
    rows.append(1<<p);J=invert(rows);assert J is not None
    pre=affine_synth(anf(rows,qs),qs,cond)
    B=[]
    for a in A:
        z=0
        for k in range(n):
            if a>>k&1:z^=J[k]
        B.append(z)
    constants=sum((0 in affine[q])<<i for i,q in enumerate(qs))
    post=affine_synth(anf(B,qs,constants),qs,cond)
    rep=pre+['CCX q%d q%d q%d'%(qs[0],qs[1],qs[-1])+cond]+post
    assert symbolic([parse(s) for s in rep],qs)==w
    return rep

def optimize(lines,limit,span=96):
    out=list(lines);counts=Counter();i=0
    while i<len(out):
        first=parse(out[i])
        if first is None or first[0] not in NONLINEAR:i+=1;continue
        ops=[first];nl=1;changed=False
        for j in range(i+1,min(len(out),i+span+1)):
            a=parse(out[j])
            if a is None or a[2]!=first[2]:break
            ops.append(a)
            if a[0] not in NONLINEAR:continue
            nl+=1;counts['windows_examined']+=1
            qs=sorted(set(q for _,a,_ in ops for q in a))
            w=symbolic(ops,qs)
            rep=synth(w,qs,first[2])
            if rep is not None:
                after=sum(parse(s)[0] in NONLINEAR for s in rep)
                if after<nl:
                    assert symbolic([parse(s) for s in rep],qs)==w
                    out[i:j+1]=rep;counts['windows_rewritten']+=1
                    counts['charged_removed']+=nl-after
                    i=max(0,i-span);changed=True;break
            if nl>=limit:break
        if not changed:i+=1
    return out,dict(counts)
def tests():
    examples=[
      (['CCX q0 q1 q2','CX q3 q1','CCX q0 q1 q2'],1),
      (['CCX q0 q1 q2','CCX q0 q1 q3'],1),
      (['CCX q0 q1 q2','CCX q0 q3 q2'],1),
      (['CCX q0 q1 q2','CCX q0 q1 q2'],2),
      (['CCX q0 q1 q2','CCX q3 q4 q2'],0),
      (['CCX q0 q1 q2','HMR q4 b0','CCX q0 q3 q2'],0),
      (['CCX q0 q1 q2 if b0','CX q3 q1 if b0','CCX q0 q1 q2 if b0'],1),
      (['CSWAP q0 q1 q2','CX q3 q1','CSWAP q0 q1 q2'],1)]
    for ls,n in examples:
        _,c=optimize(ls,3)
        assert c.get('charged_removed',0)==n,(ls,c,n)
    # Exhaust every invertible affine coordinate frame on 3 wires by
    # checking all conjugated Toffolis; include overlapping controls.
    from itertools import product
    count=0
    for rows in product(range(1,8),repeat=3):
        inv=invert(rows)
        if inv is None:continue
        qs=list(range(3))
        pre=affine_synth(anf(rows,qs),qs,'')
        post=affine_synth(anf(inv,qs),qs,'')
        w=symbolic([parse(s) for s in pre+['CCX q0 q1 q2']+post],qs)
        assert synth(w,qs,'') is not None
        count+=1
    return len(examples)+count
def main():
    p=argparse.ArgumentParser();p.add_argument('baseline');p.add_argument('out');p.add_argument('--limit',type=int,default=3);a=p.parse_args()
    checks=tests();out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    b=km.Circuit.from_file(a.baseline,format='kmb');b.to_file(str(out/'baseline.kmx'),format='kmx')
    ls=(out/'baseline.kmx').read_text().splitlines();new,c=optimize(ls,a.limit)
    (out/'invsqrt.kmx').write_text('\n'.join(new)+'\n')
    k=km.Circuit.from_file(str(out/'invsqrt.kmx'),format='kmx');k.to_file(str(out/'invsqrt.kmb'),format='kmb')
    def stats(x):
        s=x.operation_statistics()
        return dict(Q=x.num_qubits,ops=len(x),static_toffoli=s.num_toffoli_like,T=s.num_t_like,R=s.num_z_pow(min_clifford_hierarchy_level=4))
    receipt=dict(limit=a.limit,unit_tests=checks,counts=c,baseline=stats(b),candidate=stats(k),candidate_sha256=hashlib.sha256((out/'invsqrt.kmb').read_bytes()).hexdigest())
    (out/'rank-one.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt),flush=True)
if __name__=='__main__':main()
