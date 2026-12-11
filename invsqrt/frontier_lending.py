"""INV-070: exact affine lending across idle intervals at peak pressure.

Analyze the original monomial circuit. A borrowed wire is never referenced
inside its interval; independently prove its reconstruction at both ends.
No sampled identity or optimizer assumption is used to authorize lending.
"""
import argparse,hashlib,json,re,bisect
from collections import Counter,defaultdict
from pathlib import Path
import kickmix as km
from frontier_predicate import rewrite
from frontier_pack import allocate,refs,opcode

def terms(v):
    return ({():v} if v else {}) if isinstance(v,int) else {tuple(sorted(k)):z for k,z in v.items()}
def xor(a,b):
    a=a.copy()
    for k,z in b.items():
        v=a.get(k,0)^z
        if v:a[k]=v
        elif k in a:del a[k]
    return a
def pivot(a):
    k=max(a)
    return k,a[k].bit_length()-1

def relation(w,t,mask):
    """Exact sparse Gaussian elimination over full input/outcome ANF coefficients."""
    if w[t] is None or w[t]==0:return None
    basis={};q=len(w)
    cols=[(q,{():mask})]+[(k,terms(v)) for k,v in enumerate(w) if k!=t and v is not None and v!=0]
    for k,u in cols:
        tag=1<<k
        while u:
            p=pivot(u)
            if p not in basis:basis[p]=(u,tag);break
            v,j=basis[p];u=xor(u,v);tag^=j
    u=terms(w[t]);tag=0
    while u:
        p=pivot(u)
        if p not in basis:return None
        v,j=basis[p];u=xor(u,v);tag^=j
    form=(bool(tag>>q&1),tuple(k for k in range(q) if tag>>k&1))
    proof={():mask} if form[0] else {}
    for k in form[1]:proof=xor(proof,terms(w[k]))
    assert proof==terms(w[t]) and t not in form[1]
    return form

def inspect(lines,q,inputs,observer):
    new,_,_=rewrite(lines,q,inputs,observer=observer,inspect_only=True)
    assert new==[s for s in lines if s], 'unexpected rewrite or empty line'
def pressure(lines,q,inputs):
    z=[];depth=[]
    def obs(j,w,d):
        assert j==len(z)
        z.append(sum(1<<k for k,u in enumerate(w) if u==0));depth.append(d)
    inspect(lines,q,inputs,obs)
    need=[q-m.bit_count()+sum((m>>k)&1 for k in set(refs(s)))
          for s,m in zip(lines,z)]+[len(inputs)]
    # Register metadata isn't a data operation, but cannot create peak here.
    return z,depth,need

def find_intervals(lines,q,inputs,z,depth,need,target):
    # Only intervals that actually cover one of the over-capacity instructions.
    # Endpoints must be outside classical scopes; no work inside a scope.
    high=[j for j,v in enumerate(need[:-1]) if v>target]
    cuts=[j for j,d in enumerate(depth) if d==0]
    uses=[[-1] for _ in range(q)]
    for j,s in enumerate(lines):
        for k in set(refs(s)):uses[k].append(j)
    for k in range(q):uses[k].append(len(lines))
    raw=[]
    for t,us in enumerate(uses):
        for a,b in zip(us,us[1:]):
            if a<0 or b==len(lines):continue
            si=bisect.bisect_left(cuts,a+1)
            ei=bisect.bisect_right(cuts,b)-1
            if si>=len(cuts) or ei<si:continue
            s,e=cuts[si],cuts[ei]
            if e<=s or z[s]>>t&1 or z[e]>>t&1:continue
            lo,hi=bisect.bisect_left(high,s),bisect.bisect_left(high,e)
            if hi==lo:continue
            raw.append((s,e,t,hi-lo))
    # No need to compute ranks at all 24608 cuts; focus on the genuine peaks.
    # Cap is a search restriction, not a feasibility impossibility theorem.
    raw.sort(key=lambda c:(-c[3],-(c[1]-c[0]),c[0],c[2]))
    raw=raw[:1200]
    wanted=defaultdict(set)
    for s,e,t,_ in raw:wanted[s].add(t);wanted[e].add(t)
    forms={};mask=(1<<(1<<len(inputs)))-1
    def obs(j,w,d):
        if j not in wanted:return
        assert d==0
        for t in sorted(wanted[j]):
            f=relation(w,t,mask)
            if f is not None:forms[j,t]=f
    inspect(lines,q,inputs,obs)
    candidates=[]
    for s,e,t,k in raw:
        if (s,t) in forms and (e,t) in forms:
            candidates.append((s,e,t,forms[s,t],forms[e,t]))
    return candidates,dict(over_capacity=len(high),intervals_examined=len(raw),
         endpoint_cuts=len(wanted),proved_endpoints=len(forms),proved_intervals=len(candidates))

def conflict(a,b):
    s,e,t,pre,post=a;u,v,k,p0,p1=b
    if t==k and max(s,u)<min(e,v):return True
    # At common boundaries conservatively disallow cross-support.  This
    # avoids a scheduling dependency in the restore-before-clear order.
    return ((u<=s<=v and k in pre[1]) or (u<=e<=v and k in post[1])
         or (s<=u<=e and t in p0[1]) or (s<=v<=e and t in p1[1]))

def select(candidates,need,target):
    import numpy as np
    rem=np.asarray(need,dtype=np.int32)-target
    selected=[]
    while True:
        best=None
        for a in candidates:
            if a in selected or any(conflict(a,b) for b in selected):continue
            s,e,t,pre,post=a
            # Clearing and restoring themselves may occupy original t;
            # never claim coverage at start.  End is already excluded.
            score=int(np.count_nonzero(rem[s+1:e]>0))
            if not score:continue
            key=(score,-len(pre[1])-len(post[1]),e-s,-s,-t)
            if best is None or key>best[0]:best=(key,a)
        if best is None:break
        a=best[1];selected.append(a);s,e,*_=a;rem[s+1:e]-=1
    return selected,int(np.count_nonzero(rem>0)),int(rem.max()+target)

def insert(lines,z,depth,selected):
    starts=defaultdict(list);ends=defaultdict(list);hidden=set()
    for s,e,t,pre,post in selected:
        starts[s].append((t,pre));ends[e].append((t,post))
    out=[];trace=[]
    def cut(j):
        m=z[j]|sum(1<<k for k in hidden)
        trace.append((len(out),m,[],depth[j]))
    def emit_form(t,form):
        c,ks=form
        assert not hidden.intersection(ks)
        if c:out.append(f'X q{t}')
        out.extend(f'CX q{k} q{t}' for k in ks)
    for j,line in enumerate(lines):
        for t,form in ends[j]:
            assert t in hidden and depth[j]==0
            cut(j);emit_form(t,form);hidden.remove(t)
        for t,form in starts[j]:
            assert t not in hidden and depth[j]==0
            cut(j);emit_form(t,form);hidden.add(t)
        cut(j)
        assert not hidden.intersection(refs(line))
        out.append(line)
    assert not hidden
    cut(len(lines))
    # No zero-duration trace entries after empty forms (none for nonzero t).
    return out,trace

def test():
    # q2=x0 xor x1 is idle while q3 holds a live product; q2 is rebuilt
    # after changing q0, using a distinct endpoint relation.
    lines=['CX q0 q2','CX q1 q2','CCX q0 q1 q3','CX q1 q0',
           'CCX q0 q1 q3','CX q1 q3','CX q0 q2']
    z,d,n=pressure(lines,4,[0,1])
    saved={}
    def obs(j,w,dep):
        if j in (2,6):saved[j]=relation(w,2,15)
    inspect(lines,4,[0,1],obs)
    assert saved[2]==(False,(0,1)) and saved[6]==(False,(0,)),saved
    new,tr=insert(lines,z,d,[(2,6,2,saved[2],saved[6])])
    packed,_,peak=allocate(new,tr,[0,1],False)
    def run(ls,x,q):
        w=[x&1,(x>>1)&1]+[0]*(q-2)
        for s in ls:
            op=opcode(s);a=refs(s)
            if op=='X':w[a[0]]^=1
            elif op=='CX':w[a[1]]^=w[a[0]]
            elif op=='CCX':w[a[2]]^=w[a[0]]&w[a[1]]
            elif op=='SWAP':w[a[0]],w[a[1]]=w[a[1]],w[a[0]]
            else:raise ValueError(s)
        return w[:2],sum(w[2:])
    for x in range(4):assert run(lines,x,4)==run(packed,x,peak)
    return dict(cases=4,synthetic_width=peak)

def main():
    p=argparse.ArgumentParser();p.add_argument('baseline');p.add_argument('out');p.add_argument('--fusion',action='store_true');a=p.parse_args()
    checks=test();out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    b=km.Circuit.from_file(a.baseline,format='kmb')
    b.to_file(str(out/'baseline.kmx'),format='kmx')
    lines=[s for s in (out/'baseline.kmx').read_text().splitlines() if s]
    inputs=[int(m.group(1)) for s in lines if (m:=re.fullmatch(r'APPEND_TO_REGISTER q(\d+) r0',s.strip()))]
    assert len(inputs)==22 and len(set(inputs))==22
    fusion={}
    if a.fusion:
        from frontier_carry import fuse
        from frontier_affine import rewrite as rw
        tr=[];lines,_,_=rw(lines,b.num_qubits,inputs,False,tr)
        lines,fusion=fuse(lines,tr)
        lines=[s for s in lines if s]
    z,d,need=pressure(lines,b.num_qubits,inputs)
    print(json.dumps(dict(pressure_histogram=dict(Counter(need)),peak=max(need))),flush=True)
    best=(b.num_qubits,0,lines,None,[])
    reports=[]
    for target in (38,37,36):
        cs,report=find_intervals(lines,b.num_qubits,inputs,z,d,need,target)
        sel,left,estimate=select(cs,need,target)
        new,trace=insert(lines,z,d,sel)
        packed,cnt,peak=allocate(new,trace,inputs,False)
        report.update(target=target,selected=len(sel),uncovered=left,estimated_peak=estimate,
                      physical_peak=peak,packing=cnt,examples=sel[:12])
        reports.append(report);print(json.dumps(report),flush=True)
        if (peak,len(packed))<(best[0],len(best[2])):best=(peak,len(packed),packed,cnt,sel)
    peak,_,new,cnt,sel=best
    (out/'invsqrt.kmx').write_text('\n'.join(new)+'\n')
    c=km.Circuit.from_file(str(out/'invsqrt.kmx'),format='kmx');assert c.num_qubits==peak
    c.to_file(str(out/'invsqrt.kmb'),format='kmb')
    def stats(x):
        s=x.operation_statistics()
        return dict(Q=x.num_qubits,ops=len(x),static_toffoli=s.num_toffoli_like,T=s.num_t_like,R=s.num_z_pow(min_clifford_hierarchy_level=4))
    receipt=dict(mode='affine_idle_lending',unit_tests=checks,fusion=fusion,
        intervals=sel,search=reports,baseline=stats(b),candidate=stats(c),
        baseline_sha256=hashlib.sha256(Path(a.baseline).read_bytes()).hexdigest(),
        candidate_sha256=hashlib.sha256((out/'invsqrt.kmb').read_bytes()).hexdigest())
    (out/'lending.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt),flush=True)
if __name__=='__main__':main()
