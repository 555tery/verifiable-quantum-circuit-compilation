"""INV-075: nonlinear endpoint lending, one AND plus affine per endpoint.
Exact full input/outcome ANF checks authorize each loan; sampled projections
only propose certificates. Non-overlapping loan intervals for simple safety.
"""
import argparse,bisect,hashlib,json,random,re
from collections import Counter,defaultdict
from pathlib import Path
import kickmix as km
from frontier_lending import pressure,inspect,terms,xor
from frontier_pack import allocate,refs

def mul(a,b):
    d={}
    for k,v in a.items():
        for l,z in b.items():
            m=tuple(sorted(set(k)|set(l)))
            d[m]=d.get(m,0)^(v&z)
    return {k:v for k,v in d.items() if v}

def proposal(w,t,mask,project):
    if w[t] is None or w[t]==0:return None
    cols={k:terms(v) for k,v in enumerate(w) if k!=t and v is not None and v!=0}
    q=len(w);cols[q]={():mask}
    wp={k:project(v) for k,v in cols.items()}
    basis={}
    def reduce(z,tag=0):
        while z:
            p=z.bit_length()-1
            if p not in basis:break
            v,s=basis[p];z^=v;tag^=s
        return z,tag
    # For residue comparisons reduction must clear every pivot, not just
    # the leading reducible prefix.
    def quotient(z):
        tag=0
        for p,(v,s) in sorted(basis.items(),reverse=True):
            if z>>p&1:z^=v;tag^=s
        return z,tag
    for k,z in wp.items():
        z,tag=reduce(z,1<<k)
        if z:basis[z.bit_length()-1]=(z,tag)
    target=terms(w[t]);r,tag=quotient(project(target))
    candidates=[]
    if r==0:candidates.append((None,tag))
    keys=sorted(k for k in cols if k!=q)
    for i,k in enumerate(keys):
        for l in keys[i+1:]:
            z,s=quotient(wp[k]&wp[l])
            if z==r:candidates.append(((k,l),tag^s))
    for pair,tag in candidates[:64]:
        ks=tuple(k for k in keys if tag>>k&1);c=bool(tag>>q&1)
        proof={():mask} if c else {}
        for k in ks:proof=xor(proof,cols[k])
        if pair:proof=xor(proof,mul(cols[pair[0]],cols[pair[1]]))
        if proof==target:return c,ks,pair
    return None

def projector(n,seed):
    rng=random.Random(seed);nb=(n+7)//8;ix=sorted(rng.sample(range(nb),min(nb,96)))
    width=len(ix)*8; pm=(1<<width)-1
    symbols={}
    def project(p):
        z=0
        for mon,c in p.items():
            bb=c.to_bytes(nb,'little')
            v=int.from_bytes(bytes(bb[j] for j in ix),'little')
            for k in mon:
                if k not in symbols:symbols[k]=rng.getrandbits(width)
                v&=symbols[k]
            z^=v
        return z
    return project

def candidates(lines,q,z,depth,need,limit):
    high=[i for i,v in enumerate(need[:-1]) if v==q]
    cuts=[i for i,d in enumerate(depth) if d==0];uses=[[] for _ in range(q)]
    for i,s in enumerate(lines):
        for k in set(refs(s)):uses[k].append(i)
    raw=[]
    for t,us in enumerate(uses):
        for a,b in zip(us,us[1:]):
            i=bisect.bisect_left(cuts,a+1);j=bisect.bisect_right(cuts,b)-1
            if i>=len(cuts) or j<i:continue
            s,e=cuts[i],cuts[j]
            if e<=s+1 or z[s]>>t&1 or z[e]>>t&1:continue
            h=bisect.bisect_left(high,e)-bisect.bisect_left(high,s+1)
            if h:raw.append((s,e,t,h))
    return sorted(raw,key=lambda v:(-v[3],v[0],v[2]))[:limit]

def emit(lines,z,depth,sel):
    starts={s:(t,a) for s,e,t,a,b in sel};ends={e:(t,b) for s,e,t,a,b in sel}
    hidden=set();out=[];trace=[]
    def cut(j):trace.append((len(out),z[j]|sum(1<<k for k in hidden),[],depth[j]))
    def form(t,f):
        c,ks,p=f;assert t not in ks and (not p or t not in p)
        assert not hidden.intersection(ks) and (not p or not hidden.intersection(p))
        if c:out.append(f'X q{t}')
        out.extend(f'CX q{k} q{t}' for k in ks)
        if p:out.append(f'CCX q{p[0]} q{p[1]} q{t}')
    for j,line in enumerate(lines):
        if j in ends:
            t,f=ends[j];assert t in hidden
            # t is logically zero until the restoration; materialize once
            # before the entire reconstruction sequence.
            cut(j);form(t,f);hidden.remove(t)
        if j in starts:
            t,f=starts[j];assert not hidden
            cut(j);form(t,f);hidden.add(t)
        cut(j);assert not hidden.intersection(refs(line));out.append(line)
    assert not hidden;cut(len(lines));return out,trace

def test():
    # An AND-only dependent wire, and its affine+AND extension.
    w=[0b1100,0b1010,0b1000,0b0111]
    p=lambda d:d.get((),0)
    a=proposal(w,2,15,p);assert a is not None
    a=proposal([12,10,8],2,15,p);assert a==(False,(),(0,1)),a
    a=proposal([12,10,7],2,15,p);assert a==(True,(),(0,1)),a
    # No quadratic certificate for the cubic product of three independent inputs.
    a=proposal([0xf0,0xcc,0xaa,0x80],3,255,p);assert a is None,a
    return 4

def main():
    p=argparse.ArgumentParser();p.add_argument('baseline');p.add_argument('out');p.add_argument('--limit',type=int,default=300);a=p.parse_args()
    checks=test();out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    b=km.Circuit.from_file(a.baseline,format='kmb');b.to_file(str(out/'baseline.kmx'),format='kmx')
    ls=[s for s in (out/'baseline.kmx').read_text().splitlines() if s]
    inputs=[int(m.group(1)) for s in ls if (m:=re.fullmatch(r'APPEND_TO_REGISTER q(\d+) r0',s.strip()))]
    assert len(inputs)==22 and len(set(inputs))==22
    q=b.num_qubits;z,d,need=pressure(ls,q,inputs)
    raw=candidates(ls,q,z,d,need,a.limit);wanted=defaultdict(set)
    for s,e,t,h in raw:wanted[s].add(t);wanted[e].add(t)
    forms={};n=1<<len(inputs);mask=(1<<n)-1;proj=projector(n,75075)
    def obs(j,w,dep):
        if j not in wanted:return
        assert dep==0
        for t in sorted(wanted[j]):
            f=proposal(w,t,mask,proj)
            if f is not None:forms[j,t]=f
    inspect(ls,q,inputs,obs)
    cs=[(s,e,t,forms[s,t],forms[e,t]) for s,e,t,h in raw if (s,t) in forms and (e,t) in forms]
    sel=[];covered=set()
    for s,e,t,a0,a1 in cs:
        if any(max(s,u)<=min(e,v) for u,v,*_ in sel):continue
        h={i for i in range(s+1,e) if need[i]==q}
        if h-covered:sel.append((s,e,t,a0,a1));covered|=h
    new,tr=emit(ls,z,d,sel)
    packed,cnt,peak=allocate(new,tr,inputs,False)
    # No width improvement => keep pinned baseline; additional Toffoli not justified.
    if peak>=q:packed=ls;peak=q
    (out/'invsqrt.kmx').write_text('\n'.join(packed)+'\n')
    k=km.Circuit.from_file(str(out/'invsqrt.kmx'),format='kmx');assert k.num_qubits==peak
    k.to_file(str(out/'invsqrt.kmb'),format='kmb')
    def stats(x):
        s=x.operation_statistics()
        return dict(Q=x.num_qubits,ops=len(x),static_toffoli=s.num_toffoli_like,T=s.num_t_like,R=s.num_z_pow(min_clifford_hierarchy_level=4))
    receipt=dict(limit=a.limit,unit_tests=checks,intervals=len(raw),endpoint_cuts=len(wanted),proved_endpoints=len(forms),proved_intervals=len(cs),selected=len(sel),covered_peak_cuts=len(covered),peak_cuts=sum(v==q for v in need),packing=cnt,baseline=stats(b),candidate=stats(k),candidate_sha256=hashlib.sha256((out/'invsqrt.kmb').read_bytes()).hexdigest())
    (out/'nonlinear-lending.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt),flush=True)
if __name__=='__main__':main()
