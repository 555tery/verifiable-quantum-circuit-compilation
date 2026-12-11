"""INV-084: distant Toffoli pairs with affine residual, not necessarily equal.
Exact integer bitplanes certify the reachable Boolean functions. Only
unconditional CCX at scope-free cuts; other targets are unaffected.
"""
import argparse,hashlib,json,re,random
from collections import Counter
from pathlib import Path
import kickmix as km
from frontier_lending import inspect
from frontier_pack import refs

def reducer(w,t,mask,project):
    basis={}
    available={k:v for k,v in enumerate(w) if k!=t and isinstance(v,int) and v}
    q=len(w);available[q]=mask
    def reduce(z,tag):
        while z:
            p=z.bit_length()-1
            if p not in basis:break
            v,g=basis[p];z^=v;tag^=g
        return z,tag
    for k,v in available.items():
        z,tag=reduce(project(v),1<<k)
        if z:basis[z.bit_length()-1]=z,tag
    def solve(v):
        z,tag=reduce(project(v),0)
        if z:return None
        check=0;form=[]
        for k,f in available.items():
            if tag>>k&1:check^=f;form.append(k)
        if check!=v:return None
        return form
    return solve

def optimize(lines,q,inputs,limit):
    n=1<<len(inputs);mask=(1<<n)-1;nb=(n+7)//8
    rng=random.Random(84084);ix=sorted(rng.sample(range(nb),min(nb,96)))
    def proj(v):
        b=v.to_bytes(nb,'little')
        return int.from_bytes(bytes(b[i] for i in ix),'little')
    pending={};deleted=set();repl={};counts=Counter()
    def observer(j,w,d):
        if j==len(lines):return
        s=lines[j];tok=s.split('#',1)[0].split()
        if not tok:return
        op=tok[0];a=refs(s)
        if d or op in ('PUSH_CONDITION','POP_CONDITION','REGISTER','APPEND_TO_REGISTER','INFO_TAG'):
            pending.clear();return
        if op=='CCX' and 'if' not in tok and len(set(a))==3:
            u,v,t=a
            if isinstance(w[u],int) and isinstance(w[v],int):
                f=w[u]&w[v]
                if t in pending:
                    i,g=pending[t]
                    if j-i<=limit:
                        counts['pair_trials']+=1
                        form=reducer(w,t,mask,proj)(f^g)
                        if form is not None:
                            deleted.add(i);repl[j]=['X q'+str(t) if k==q else 'CX q'+str(k)+' q'+str(t) for k in form]
                            counts['pairs_removed']+=1
                            counts['affine_residual_gates']+=len(form)
                            if f!=g:counts['nonzero_residual_pairs']+=1
                            pending.clear();return
                pending[t]=j,f
        # Same target may undergo independent X/CX/CCX XOR updates.
        # Any observation, phase, reset, swap or conditional scope on it
        # prevents postponement. A target in its own controls is forbidden.
        writeonly=a[-1] if op in ('CX','CCX') and len(set(a))==len(a) else a[0] if op=='X' and len(a)==1 else None
        for k in a:
            if k!=writeonly:pending.pop(k,None)
        for k in list(pending):
            if j-pending[k][0]>limit:del pending[k]
    inspect(lines,q,inputs,observer)
    out=[]
    for j,s in enumerate(lines):
        if j in deleted:continue
        out.extend(repl.get(j,[s]))
    return out,dict(counts)

def tests():
    a=['CCX q0 q1 q2','X q0','CCX q0 q1 q2']
    b,c=optimize(a,3,[0,1],128);assert b==['X q0','CX q1 q2'],(b,c)
    a=['CCX q0 q1 q2','Z q2','X q0','CCX q0 q1 q2']
    b,c=optimize(a,3,[0,1],128);assert b==a,(b,c)
    a=['CCX q0 q1 q3','CCX q0 q2 q3']
    b,c=optimize(a,4,[0,1,2],128);assert b==a,(b,c)
    a=['CCX q0 q1 q2','CX q1 q2','X q0','CCX q0 q1 q2']
    b,c=optimize(a,3,[0,1],128);assert b==['CX q1 q2','X q0','CX q1 q2'],(b,c)
    # Independent exhaustive data replay on the four unit-test inputs.
    def run(ls,x):
        w=[x&1,(x>>1)&1,0]
        for s in ls:
            a=refs(s);op=s.split()[0]
            if op=='X':w[a[0]]^=1
            elif op=='CX':w[a[1]]^=w[a[0]]
            elif op=='CCX':w[a[2]]^=w[a[0]]&w[a[1]]
        return w
    for x in range(4):assert run(a,x)==run(b,x)
    return 8

def main():
    p=argparse.ArgumentParser();p.add_argument('baseline');p.add_argument('out');p.add_argument('--limit',type=int,default=128);a=p.parse_args()
    checks=tests();out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    b=km.Circuit.from_file(a.baseline,format='kmb');b.to_file(str(out/'baseline.kmx'),format='kmx')
    ls=[s for s in (out/'baseline.kmx').read_text().splitlines() if s]
    inputs=[int(m.group(1)) for s in ls if (m:=re.fullmatch(r'APPEND_TO_REGISTER q(\d+) r0',s.strip()))]
    assert len(inputs)==22 and len(set(inputs))==22
    c={};history=[]
    # Fresh exact interpreter pass after each accepted set of pairs.
    for i in range(3):
        new,c=optimize(ls,b.num_qubits,inputs,a.limit);history.append(c)
        if new==ls:break
        ls=new
    (out/'invsqrt.kmx').write_text('\n'.join(ls)+'\n')
    k=km.Circuit.from_file(str(out/'invsqrt.kmx'),format='kmx');k.to_file(str(out/'invsqrt.kmb'),format='kmb')
    def stats(x):
        s=x.operation_statistics()
        return dict(Q=x.num_qubits,ops=len(x),static_toffoli=s.num_toffoli_like,T=s.num_t_like,R=s.num_z_pow(min_clifford_hierarchy_level=4))
    receipt=dict(limit=a.limit,unit_tests=checks,history=history,baseline=stats(b),candidate=stats(k),candidate_sha256=hashlib.sha256((out/'invsqrt.kmb').read_bytes()).hexdigest())
    (out/'affine-residual-pairs.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt),flush=True)
if __name__=='__main__':main()
