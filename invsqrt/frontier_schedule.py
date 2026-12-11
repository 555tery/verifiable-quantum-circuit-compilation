"""INV-081: dependency-preserving liveness scheduling of actual circuit.
No gate deletion; commute only disjoint writes/readers, with ordered HMR.
Exact zero masks come from full input/outcome symbolic replay.
"""
import argparse,hashlib,json,re
from collections import Counter,defaultdict
from pathlib import Path
import kickmix as km
from frontier_lending import pressure
from frontier_pack import allocate,refs,opcode

def rw(s):
    tok=s.split('#',1)[0].split()
    if not tok:return None
    op=tok[0];a=refs(s)
    r=set(a);w=set()
    if op in ('X','R','HMR'):w.add(a[0])
    elif op in ('CX','CCX'):w.add(a[-1])
    elif op in ('SWAP','CSWAP'):w.update(a[-2:])
    elif op not in ('NEG','Z','CZ','CCZ','Z_POW','S','S_DAG','T','T_DAG','BIT_INVERT'):return None
    if 'if' in tok:r.add(tok[-1])
    if op=='HMR':
        b=next(t for t in tok[1:tok.index('if') if 'if' in tok else len(tok)] if re.fullmatch(r'b\d+',t))
        w.update((b,'measurement-order'))
        r.add('measurement-order')
    if op=='BIT_INVERT':
        b=tok[1];r.add(b);w.add(b)
    # Conditional operations depend on original value of their target.
    return r,w

def schedule_block(lines,z,lo,hi,q,mode):
    ids=list(range(lo,hi));pred={j:set() for j in ids};succ=defaultdict(set)
    last={};readers=defaultdict(set);ws={}
    for j in ids:
        r,w=rw(lines[j]);ws[j]=sum(1<<k for k in w if isinstance(k,int))
        dep={last[k] for k in r|w if k in last}
        for k in w:dep.update(readers[k])
        pred[j]=dep
        for k in dep:succ[k].add(j)
        for k in r-w:readers[k].add(j)
        for k in w:last[k]=j;readers[k].clear()
    critical={}
    for j in reversed(ids):critical[j]=1+max((critical[k] for k in succ[j]),default=0)
    ready={j for j in ids if not pred[j]};order=[];zero=z[lo]
    rm={j:sum(1<<k for k in set(refs(lines[j]))) for j in ids}
    def cost(j):
        after=(zero&~ws[j])|(z[j+1]&ws[j])
        before_count=q-zero.bit_count()
        inst=before_count+(zero&rm[j]).bit_count()
        live=q-after.bit_count()
        return (max(inst,live),live,inst,-critical[j],j) if mode=='live' else (max(inst,live),inst,live,-critical[j],j)
    while ready:
        j=min(ready,key=cost);ready.remove(j);order.append(j)
        # Reordering preserves the sequence of all writes to each wire;
        # known-zero status before every referenced wire must match original.
        assert (zero&rm[j])==(z[j]&rm[j]),(j,lo,hi)
        zero=(zero&~ws[j])|(z[j+1]&ws[j])
        for k in succ[j]:
            pred[k].remove(j)
            if not pred[k]:ready.add(k)
    assert len(order)==len(ids) and zero==z[hi]
    def objective(order):
        zero=z[lo];hist=Counter()
        for j in order:
            hist[q-zero.bit_count()+(zero&rm[j]).bit_count()]+=1
            zero=(zero&~ws[j])|(z[j+1]&ws[j])
        return tuple(hist[k] for k in range(q,0,-1))
    return order if objective(order)<objective(ids) else ids

def reorder(lines,z,depth,q,span,mode):
    out=[];counts=Counter();i=0
    while i<len(lines):
        if depth[i] or rw(lines[i]) is None:
            out.append(lines[i]);i+=1;continue
        j=i+1
        while j<len(lines) and j-i<span and not depth[j] and rw(lines[j]) is not None:j+=1
        order=schedule_block(lines,z,i,j,q,mode)
        counts['blocks']+=1
        if order!=list(range(i,j)):
            counts['changed_blocks']+=1;counts['moved_ops']+=sum(k!=p for k,p in zip(range(i,j),order))
        out.extend(lines[k] for k in order);i=j
    assert len(out)==len(lines) and Counter(out)==Counter(lines)
    return out,dict(counts)

def tests():
    # Compute first temporary, consume/erase it after another independent
    # temporary is created. Scheduler may move the independent creation later.
    lines=['CX q0 q2','CX q1 q3','CX q2 q0','CX q2 q0','CX q0 q2','CX q1 q3']
    z,d,n=pressure(lines,4,[0,1]);new,c=reorder(lines,z,d,4,64,'live')
    z2,d2,n2=pressure(new,4,[0,1]);assert max(n2)<=max(n)
    # Shared control can commute; read-after-write and classical feedforward cannot.
    lines=['CCX q0 q1 q2','HMR q2 b0','Z q0 if b0','HMR q3 b1','X q1 if b1','BIT_INVERT b0','X q0 if b0']
    z,d,n=pressure(lines,4,[0,1]);new,c=reorder(lines,z,d,4,64,'live')
    assert new.index('HMR q2 b0')<new.index('Z q0 if b0')<new.index('BIT_INVERT b0')<new.index('X q0 if b0')
    assert new.index('HMR q2 b0')<new.index('HMR q3 b1')
    return 4

def main():
    p=argparse.ArgumentParser();p.add_argument('baseline');p.add_argument('out');p.add_argument('--limit',type=int,default=128);a=p.parse_args()
    checks=tests();out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    b=km.Circuit.from_file(a.baseline,format='kmb');b.to_file(str(out/'baseline.kmx'),format='kmx')
    ls=[s for s in (out/'baseline.kmx').read_text().splitlines() if s]
    inputs=[int(m.group(1)) for s in ls if (m:=re.fullmatch(r'APPEND_TO_REGISTER q(\d+) r0',s.strip()))]
    assert len(inputs)==22 and len(set(inputs))==22
    q=b.num_qubits;z,d,n=pressure(ls,q,inputs);baseline_hist=dict(Counter(n))
    history=[];best=(q,ls)
    for mode in ('live','inst'):
        new,c=reorder(ls,z,d,q,a.limit,mode)
        zz,dd,nn=pressure(new,q,inputs)
        # Certified independent replay, not inferred zero trace.
        tr=[(j,v,[],dd[j]) for j,v in enumerate(zz)]
        packed,cnt,peak=allocate(new,tr,inputs,False)
        history.append(dict(mode=mode,counts=c,pressure=dict(Counter(nn)),packing=cnt,physical_peak=peak))
        print(json.dumps(history[-1]),flush=True)
        if peak<best[0]:best=(peak,packed)
    peak,ls=best
    (out/'invsqrt.kmx').write_text('\n'.join(ls)+'\n')
    k=km.Circuit.from_file(str(out/'invsqrt.kmx'),format='kmx');assert k.num_qubits==peak
    k.to_file(str(out/'invsqrt.kmb'),format='kmb')
    def stats(x):
        s=x.operation_statistics()
        return dict(Q=x.num_qubits,ops=len(x),static_toffoli=s.num_toffoli_like,T=s.num_t_like,R=s.num_z_pow(min_clifford_hierarchy_level=4))
    receipt=dict(limit=a.limit,unit_tests=checks,baseline_pressure=baseline_hist,history=history,baseline=stats(b),candidate=stats(k),candidate_sha256=hashlib.sha256((out/'invsqrt.kmb').read_bytes()).hexdigest())
    (out/'schedule.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt),flush=True)
if __name__=='__main__':main()
