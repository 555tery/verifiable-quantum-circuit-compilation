"""INV-083: exact rank/angle-snap bounds in the unwrapped phase chart.
Use the actual v155 phase feature basis, exact rational inverse certificates
and full-domain integer feasibility. No assertion about wrapped alternatives.
"""
import argparse,hashlib,json
from fractions import Fraction
from pathlib import Path
import numpy as np
import sympy as sp
import kickmix as km
import frontier_phase_refit as f

def choose(codes,order,m):
    basis={};rows=[]
    for ix in order:
        x=int(codes[ix]);v=x
        while v:
            p=v.bit_length()-1
            if p not in basis:
                basis[p]=v;rows.append(int(ix));break
            v^=basis[p]
        if len(rows)==m:break
    return rows

def certificate(codes,residual,tol,rows,m):
    A=sp.Matrix([[(int(codes[ix])>>j)&1 for j in range(m)] for ix in rows])
    assert A.rows==m and A.cols==m
    inv=A.inv();assert inv*A==sp.eye(m)
    # e + A*d must lie in [-tol,tol]; exploit asymmetric intervals.
    low=[];high=[]
    for j in range(m):
        l=sp.Integer(0);h=sp.Integer(0)
        for k,ix in enumerate(rows):
            a=inv[j,k]
            L=-int(tol[ix])-int(residual[ix]);H=int(tol[ix])-int(residual[ix])
            l+=min(a*L,a*H);h+=max(a*L,a*H)
        low.append(int(sp.ceiling(l)));high.append(int(sp.floor(h)))
    return low,high

def test():
    c=np.array([1,2,3],dtype=np.uint64)
    e=np.array([1,-1,0],dtype=np.int64);t=np.array([3,5,7],dtype=np.int64)
    rows=choose(c,range(3),2)
    assert rows==[0,1] and certificate(c,e,t,rows,2)==([-4,-4],[2,6])
    assert choose(np.array([1,1,1],dtype=np.uint64),range(3),2)==[0]
    return 3

def main():
    p=argparse.ArgumentParser();p.add_argument('baseline');p.add_argument('out');p.add_argument('--limit',type=int,default=8);a=p.parse_args()
    checks=test();out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    b=km.Circuit.from_file(a.baseline,format='kmb');b.to_file(str(out/'baseline.kmx'),format='kmx')
    ls=(out/'baseline.kmx').read_text().splitlines()
    pos,angles,codes,e,t=f.features(b,ls,out);m=len(pos)
    # Nested suffixes plus reproducible shuffled suffixes. Every certificate
    # uses actual valid inputs; intersect intervals from all invertible sets.
    n=len(codes);rng=np.random.default_rng(83083);certs=[];lo=None;hi=None
    for i in range(a.limit):
        start=max(0,n-max(4096, n//(2**(i%8+1))))
        if i%2==0:order=range(n-1,start-1,-1)
        else:order=rng.permutation(np.arange(start,n,dtype=np.int64))
        rows=choose(codes,order,m)
        if len(rows)!=m:
            certs.append(dict(rank=len(rows),start=start));continue
        L,H=certificate(codes,e,t,rows,m)
        lo=L if lo is None else [max(x,y) for x,y in zip(lo,L)]
        hi=H if hi is None else [min(x,y) for x,y in zip(hi,H)]
        certs.append(dict(rank=m,start=start,rows=[x+1 for x in rows]))
    # Always include all-domain rank search if suffix rank deficient.
    if lo is None:
        rows=choose(codes,range(n-1,-1,-1),m)
        if len(rows)==m:
            lo,hi=certificate(codes,e,t,rows,m)
            certs.append(dict(rank=m,start=0,rows=[x+1 for x in rows]))
    margin=int(np.min(t-np.abs(e)));best=(f.cost(angles,margin),margin,np.zeros(m,dtype=np.int64),{})
    snaps=[]
    if lo is not None:
        assert all(l<=0<=h for l,h in zip(lo,hi))
        # All candidate displacements in this unwrapped chart are bounded.
        # Only the closest snap on either side need be considered if bound
        # widths are smaller than the spacing between successive snaps.
        step=1<<61
        for j,v in enumerate(angles):
            first=(v+lo[j]+step-1)//step
            last=(v+hi[j])//step
            for k in range(first,min(last,first+8)+1):
                d=k*step-v
                if d:snaps.append((j,d))
        cap=max(abs(z) for z in lo+hi)
        f.BOUND=min(max(1,cap),1<<56)
        # Exact feasibility over every promised input after numerical LP.
        for j,d in snaps:
            if abs(d)>f.BOUND:continue
            r=f.fit(codes,e,t,m,{j:d})
            if r is None:continue
            mm,delta=r
            aa=[(v+int(x))%f.U for v,x in zip(angles,delta)]
            val=f.cost(aa,mm)
            if val[0]<best[0][0]:best=(val,mm,delta,{j:d})
    score,mm,delta,chosen=best
    new=ls.copy()
    for i,v,d in zip(pos,angles,delta):
        a0=(v+int(d))%f.U
        new[i]=f.set_angle(new[i],Fraction(a0,1<<63)) if a0 else ''
    assert int(np.min(t-np.abs(e+f.delta_phase(codes,delta))))==mm and mm>0
    k=f.circuit(new,out/'invsqrt.kmx');k.to_file(str(out/'invsqrt.kmb'),format='kmb')
    rec=dict(unit_tests=checks,limit=a.limit,certificates=certs,lower=lo,upper=hi,eligible_snaps=snaps,chosen=chosen,margin=mm,estimated_score=score[0],R=score[1],delta=delta.tolist(),candidate_sha256=hashlib.sha256((out/'invsqrt.kmb').read_bytes()).hexdigest())
    (out/'phase-rank.json').write_text(json.dumps(rec,indent=2));print(json.dumps(rec),flush=True)
    (out/'marker.kmx').unlink()
if __name__=='__main__':main()
