"""INV-085: multi-product affine quotient across distant target XORs.
Support identical classical predicates and exact symbolic measurement ANF.
Projection proposes subsets; exact full-domain coefficient equality proves.
"""
import argparse,hashlib,json,re
from collections import Counter
from pathlib import Path
import kickmix as km
from frontier_lending import inspect,terms,xor
from frontier_nonlinear_lending import mul,projector
from frontier_pack import refs

def optimize(lines,q,inputs,limit):
    n=1<<len(inputs);mask=(1<<n)-1;project=projector(n,85085)
    pending={};deleted=set();repl={};counts=Counter()
    def observer(j,w,d):
        if j==len(lines):return
        s=lines[j];tok=s.split('#',1)[0].split()
        if not tok:return
        op=tok[0];a=refs(s)
        cond=tok[-1] if 'if' in tok else None
        if d or op in ('PUSH_CONDITION','POP_CONDITION','REGISTER','APPEND_TO_REGISTER','INFO_TAG'):
            pending.clear();return
        if op=='CCX' and len(a)==3 and len(set(a))==3:
            u,v,t=a
            if w[u] is not None and w[v] is not None:
                f=mul(terms(w[u]),terms(w[v]));fp=project(f)
                key=(t,cond);old=pending.get(key,[])
                counts['products']+=1
                if old:
                    cols={k:terms(z) for k,z in enumerate(w) if k!=t and z is not None and z!=0}
                    cols[q]={():mask};basis={}
                    def reduce(v,tag=0):
                        for p,(x,k) in sorted(basis.items(),reverse=True):
                            if v>>p&1:v^=x;tag^=k
                        return v,tag
                    for k,g in cols.items():
                        z,tag=reduce(project(g),1<<k)
                        if z:basis[z.bit_length()-1]=z,tag
                    residues=[reduce(p)[0] for _,g,p in old]+[reduce(fp)[0]]
                    # Enumerate subsets including latest CCX. Prefer larger
                    # reductions; check every proposed exact identity.
                    matches=[];r0=residues[-1];prev=0;r=r0
                    for h in range(1,1<<len(old)):
                        gray=h^(h>>1);flip=gray^prev
                        r^=residues[flip.bit_length()-1];prev=gray
                        if not r:matches.append(gray)
                    counts['subset_trials']+=(1<<len(old))-1
                    for h in sorted(matches,key=lambda h:(-h.bit_count(),h)):
                        g=f;pp=fp;chosen=[]
                        for k,(i,v,p) in enumerate(old):
                            if h>>k&1:g=xor(g,v);pp^=p;chosen.append(i)
                        z,tag=reduce(pp);assert z==0
                        proof={};form=[]
                        for k,v in cols.items():
                            if tag>>k&1:proof=xor(proof,v);form.append(k)
                        counts['exact_checks']+=1
                        if proof!=g:continue
                        suffix=' if '+cond if cond else ''
                        repl[j]=[('X q'+str(t) if k==q else 'CX q'+str(k)+' q'+str(t))+suffix for k in form]
                        deleted.update(chosen);counts['ccx_removed']+=len(chosen)+1
                        counts['groups']+=1;counts['largest_group']=max(counts['largest_group'],len(chosen)+1)
                        if cond:counts['conditional_groups']+=1
                        pending.clear();return
                pending[key]=(old+[(j,f,fp)])[-limit:]
        # Every target observation breaks its interval. HMR/BIT_INVERT
        # can also overwrite the classical predicate of a pending group.
        writeonly=a[-1] if op in ('CX','CCX') and len(set(a))==len(a) else a[0] if op=='X' and len(a)==1 else None
        reads=set(a)-({writeonly} if writeonly is not None else set())
        overwritten={b for b in tok[1:tok.index('if') if 'if' in tok else len(tok)] if re.fullmatch(r'b\d+',b)} if op in ('HMR','BIT_INVERT','R') else set()
        for key in list(pending):
            t,c=key
            if t in reads or c in overwritten:del pending[key]
            else:
                pending[key]=[x for x in pending[key] if j-x[0]<=4096]
                if not pending[key]:del pending[key]
    inspect(lines,q,inputs,observer)
    out=[]
    for j,s in enumerate(lines):
        if j not in deleted:out.extend(repl.get(j,[s]))
    return out,dict(counts)

def tests():
    a=['CCX q0 q1 q3','CCX q0 q2 q3','CX q1 q2','CCX q0 q2 q3']
    b,c=optimize(a,4,[0,1,2],8)
    assert b==['CX q1 q2'] and c['largest_group']==3,(b,c)
    a=['HMR q4 b0','CCX q0 q1 q3 if b0','X q0','CCX q0 q1 q3 if b0']
    b,c=optimize(a,5,[0,1,2],8)
    assert b==['HMR q4 b0','X q0','CX q1 q3 if b0'],(b,c)
    a=['HMR q4 b0','CCX q0 q1 q3 if b0','BIT_INVERT b0','CCX q0 q1 q3 if b0']
    b,c=optimize(a,5,[0,1,2],8);assert b==a,(b,c)
    a=['CCX q0 q1 q3','Z q3','CCX q0 q1 q3']
    b,c=optimize(a,4,[0,1,2],8);assert b==a,(b,c)
    return 4

def main():
    p=argparse.ArgumentParser();p.add_argument('baseline');p.add_argument('out');p.add_argument('--limit',type=int,default=8);a=p.parse_args()
    checks=tests();out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    b=km.Circuit.from_file(a.baseline,format='kmb');b.to_file(str(out/'baseline.kmx'),format='kmx')
    ls=[s for s in (out/'baseline.kmx').read_text().splitlines() if s]
    inputs=[int(m.group(1)) for s in ls if (m:=re.fullmatch(r'APPEND_TO_REGISTER q(\d+) r0',s.strip()))]
    assert len(inputs)==22 and len(set(inputs))==22
    history=[]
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
    (out/'multi-residual.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt),flush=True)
if __name__=='__main__':main()
