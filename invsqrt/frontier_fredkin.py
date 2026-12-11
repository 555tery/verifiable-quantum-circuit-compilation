"""INV-063: affine reachable-state rewriting with symbolic branch recovery.
Exact Boolean polynomial in measurement symbols, coefficients are full input
bitplanes. Bounded complexity, fail closed for unsupported operations.
"""
import argparse, hashlib, json, re, random
from collections import Counter
from decimal import Decimal,localcontext
from fractions import Fraction
from pathlib import Path
import numpy as np
import kickmix as km

def pack(v):return int.from_bytes(np.packbits(v,bitorder='little').tobytes(),'little')
def fmt(a):
    with localcontext() as ctx:
        ctx.prec=200
        v=format(Decimal(a.numerator)/Decimal(a.denominator),'f')
        assert Fraction(v)==a
        return v if '.' in v else v+'.0'
def rewrite(lines,q,inputs,promised=False,term_cap=24,degree_cap=3,observer=None,inspect_only=False):
    predicate_ccx=True
    gaussian=False;trace=None;scoped=False
    # All 2^22 assignments, rather than a verifier sample.
    n=(3133452 if promised and len(inputs)==22 else 1<<len(inputs));mask=(1<<n)-1;x=np.arange(1,n+1,dtype=np.uint32) if promised and len(inputs)==22 else np.arange(n,dtype=np.uint32)
    w=[0]*q
    for j,k in enumerate(inputs):w[k]=pack((x>>j)&1)
    out=[];counts=Counter();parities={}
    label=max([int(z) for line in lines for z in re.findall(r'\bb(\d+)\b',line)]+[-1])+1
    def emit(s):out.append(s)
    symbols={};generation=0;stack=[]
    def new_symbol():
        nonlocal generation
        generation+=1
        return {frozenset([generation]):mask}
    def fresh(name):
        symbols[name]=new_symbol()
        return symbols[name]
    def local_outcome(cond):
        if not cond:return mask
        name=cond.split()[-1]
        return symbols[name] if name in symbols else fresh(name)
    def outcome(cond):
        return AND(stack[-1],local_outcome(cond)) if stack and not scoped else local_outcome(cond)
    def terms(a):
        if isinstance(a,int):return {frozenset():a} if a else {}
        return a
    def canon(d):
        d={k:v for k,v in d.items() if v}
        if not d:return 0
        if set(d)=={frozenset()}:return d[frozenset()]
        if len(d)>term_cap or any(len(k)>degree_cap for k in d):return None
        return d
    def XOR(a,b):
        if a is None or b is None:return None
        if isinstance(a,int) and isinstance(b,int):return a^b
        d=terms(a).copy()
        for k,v in terms(b).items():d[k]=d.get(k,0)^v
        return canon(d)
    def AND(a,b):
        if a==0 or b==0:return 0
        if a is None or b is None:return None
        if isinstance(a,int) and isinstance(b,int):return a&b
        d={}
        for k,v in terms(a).items():
            for l,z in terms(b).items():
                m=k|l;d[m]=d.get(m,0)^(v&z)
        return canon(d)
    def mux(p,old,new):
        if old==new:return old
        if p==0:return old
        if p==mask:return new
        return XOR(old,AND(XOR(old,new),p))
    def update(t,v,conditional):
        old=w[t]
        if not conditional and (scoped or not stack):w[t]=v
        elif old is not None and v==old:return
        else:w[t]=XOR(old,AND(XOR(old,v),outcome(conditional)))
        if not isinstance(old,int) and isinstance(w[t],int):counts['branch_recovered']+=1
    def change(t,v,conditional):
        old=w[t];w[t]=XOR(old,AND(v,outcome(conditional)))
        if not isinstance(old,int) and isinstance(w[t],int):counts['branch_recovered']+=1
    def affine(v,exclude=()):
        if not isinstance(v,int):return None
        pool={}
        for k,z in enumerate(w):
            if k not in exclude and isinstance(z,int) and z not in (0,mask):pool.setdefault(z,k)
        for c in (0,mask):
            z=v^c
            if z==0:return bool(c),[]
            if z in pool:return bool(c),[pool[z]]
        for c in (0,mask):
            z=v^c
            for a,k in pool.items():
                other=z^a
                if other in pool and pool[other]!=k:return bool(c),[k,pool[other]]
        if gaussian:
            # Exact Gaussian elimination on full bitplanes, with provenance
            # masks. No projection or sampling. Constant is an extra column.
            basis={}
            vectors=[(mask,1<<q)]+[(u,1<<k) for u,k in pool.items()]
            for u,tag in vectors:
                while u:
                    p=u.bit_length()-1
                    if p not in basis:
                        basis[p]=(u,tag);break
                    a,b=basis[p];u^=a;tag^=b
            z=v;tag=0
            while z:
                p=z.bit_length()-1
                if p not in basis:return None
                a,b=basis[p];z^=a;tag^=b
            ks=[k for k in range(q) if tag>>k&1]
            c=bool(tag>>q&1)
            check=mask if c else 0
            for k in ks:check^=w[k]
            assert check==v and not set(ks).intersection(exclude)
            counts['gaussian_forms']+=1
            return c,ks
        return None
    # Linear projection is only a proposal mechanism. Full coefficient
    # identities in the Boolean ring, not sampled agreement, authorize emission.
    rng=random.Random(69069)
    nb=(n+7)//8
    indices=sorted(rng.sample(range(nb),min(nb,128)))
    block_width=len(indices)*8
    repeats=64 if n<=64 else 1
    width=block_width*repeats
    pmask=(1<<width)-1
    prng=random.Random(69070)
    samples={}
    def project_int(v):
        bb=v.to_bytes(nb,'little')
        v=int.from_bytes(bytes(bb[j] for j in indices),'little')
        return sum(v<<(j*block_width) for j in range(repeats))
    def project(v):
        if isinstance(v,int):return project_int(v)
        z=0
        for mon,coeff in v.items():
            p=project_int(coeff)
            for k in mon:
                if k not in samples:
                    if repeats==64 and 1<=k<=6:
                        samples[k]=sum(((1<<block_width)-1)<<(j*block_width) for j in range(64) if j>>(k-1)&1)
                    else:samples[k]=prng.getrandbits(width)
                p&=samples[k]
            z^=p
        return z
    def solve(v,p,quadratic,exclude=()):
        if v is None or p is None:return None
        target=AND(v,p)
        if target is None:return None
        if target==0:return []
        available=[k for k,u in enumerate(w) if k not in exclude and u is not None and u!=0]
        if not available:return None
        pv=project(p);tw=project(target)
        wp={k:project(w[k]) for k in available}
        cols=[((),pv)]+[((k,),pv&wp[k]) for k in available]
        if quadratic:
            cols.extend(((k,l),pv&wp[k]&wp[l]) for j,k in enumerate(available) for l in available[j+1:])
        basis={}
        for j,(_,z) in enumerate(cols):
            tag=1<<j
            while z:
                pivot=z.bit_length()-1
                if pivot not in basis:
                    basis[pivot]=(z,tag);break
                u,t=basis[pivot];z^=u;tag^=t
        z=tw;tag=0
        while z:
            pivot=z.bit_length()-1
            if pivot not in basis:return None
            u,t=basis[pivot];z^=u;tag^=t
        form=[key for j,(key,_) in enumerate(cols) if tag>>j&1]
        counts['projection_solutions']+=1
        # Independently recompute the identity in the exact full bitplane ring.
        # Bounded symbolic arithmetic may reject true relations, never accept
        # a relation whose coefficient comparison is unknown.
        check=0
        for key in form:
            f=mask if not key else w[key[0]]
            if len(key)==2:f=AND(f,w[key[1]])
            check=XOR(check,AND(p,f))
            if check is None:
                counts['proof_cap_reject']+=1;return None
        if check!=target:
            counts['projection_false_positive']+=1;return None
        counts['exact_predicate_proofs']+=1
        return form
    cached=[None]*q;hashes=[None]*q
    def snapshot():
        if observer is not None:observer(len(out),w,len(stack))
        if trace is None:return
        zero=sum(1<<k for k,u in enumerate(w) if u==0)
        groups={}
        if not stack:
            for k,u in enumerate(w):
                if not isinstance(u,int) or u==0:continue
                if cached[k] is not u:cached[k]=u;hashes[k]=hash(u)
                bucket=groups.setdefault(hashes[k],[])
                group=next((g for g in bucket if w[g[0]]==u),None)
                if group is None:bucket.append([k])
                else:group.append(k)
        trace.append((len(out),zero,[g for bucket in groups.values() for g in bucket if len(g)>1],len(stack)))
    def line_for(op,qs,cond=''):return op+' '+' '.join('q'+str(k) for k in qs)+cond
    for raw in lines:
        snapshot()
        s=raw.split('#',1)[0].strip()
        if not s:emit(raw);continue
        tok=s.split();op=tok[0]
        if op in ('APPEND_TO_REGISTER','REGISTER','INFO_TAG'):emit(raw);continue
        cond=''
        if 'if' in tok:
            j=tok.index('if');assert len(tok)==j+2 and re.fullmatch(r'b\d+',tok[j+1]),s
            cond=' if '+tok[j+1];tok=tok[:j]
        qs=[int(t[1:]) for t in tok[1:] if re.fullmatch(r'q\d+',t)]
        if op=='PUSH_CONDITION':
            assert cond
            pred=outcome(cond)
            if scoped:stack.append((pred,w.copy(),symbols.copy()))
            else:stack.append(pred)
            emit(raw);continue
        if op=='POP_CONDITION':
            assert stack;frame=stack.pop()
            if scoped:
                pred,before,old_symbols=frame
                for k,old in enumerate(before):
                    after=w[k];w[k]=mux(pred,old,after)
                    if isinstance(w[k],int) and (not isinstance(after,int) or after!=w[k]):
                        counts['scope_join_recovered']+=1
                for name in set(old_symbols)|set(symbols):
                    # An absent prior label is conservatively arbitrary.
                    old=old_symbols[name] if name in old_symbols else new_symbol()
                    new=symbols[name] if name in symbols else old
                    symbols[name]=mux(pred,old,new)
                counts['scopes_joined']+=1
            emit(raw);continue
        if op=='BIT_INVERT':
            names=[z for z in tok[1:] if re.fullmatch(r'b\d+',z)]
            assert len(names)==1,s
            name=names[0];old=symbols[name] if name in symbols else fresh(name)
            symbols[name]=XOR(old,outcome(cond));emit(raw);continue
        if op in ('X','CX','CCX','SWAP','CSWAP'):
            assert len(qs)=={'X':1,'CX':2,'CCX':3,'SWAP':2,'CSWAP':3}[op]
            if op=='X':change(qs[0],mask,cond)
            elif op=='CX':change(qs[1],w[qs[0]],cond)
            elif op=='CCX':
                a,b,t=qs;v=AND(w[a],w[b])
                p=outcome(cond)
                if not inspect_only and predicate_ccx:
                    counts['predicate_ccx_examined']+=1
                    form=solve(v,p,False,[t])
                    if form is not None:
                        for key in form:
                            emit(line_for('X',[t],cond) if not key else line_for('CX',[key[0],t],cond))
                        change(t,v,cond);counts['predicate_ccx_removed']+=1;continue
                change(t,v,cond)
            elif op=='SWAP':
                a,b=qs;u,v=w[a],w[b];update(a,v,cond);update(b,u,cond)
            else:
                k,a,b=qs;delta=XOR(w[a],w[b]);v=AND(w[k],delta)
                if not inspect_only:
                    p=outcome(cond);counts['fredkin_examined']+=1
                    form=solve(v,p,False,[a,b])
                    swap=False
                    if form is None:
                        # If delta is part of the affine representation,
                        # first SWAP, then toggle both targets by the same
                        # expression in unchanged outside controls.
                        form=solve(XOR(v,delta),p,False,[a,b])
                        swap=True
                    if form is not None:
                        if swap:emit(line_for('SWAP',[a,b],cond))
                        for key in form:
                            for t in (a,b):
                                emit(line_for('X',[t],cond) if not key else line_for('CX',[key[0],t],cond))
                        change(a,v,cond);change(b,v,cond)
                        counts['fredkin_removed']+=1
                        if swap:counts['fredkin_as_swap']+=1
                        continue
                change(a,v,cond);change(b,v,cond)
            emit(raw);continue
        if op in ('HMR','R'):
            assert len(qs)==1
            update(qs[0],0,cond)
            for name in tok[1:]:
                if re.fullmatch(r'b\d+',name):
                    if cond or stack:
                        old=symbols[name] if name in symbols else new_symbol()
                        symbols[name]=mux(outcome(cond),old,new_symbol())
                    else:fresh(name)
            emit(raw);continue
        if op in ('Z_POW','NEG','Z','S','S_DAG','T','T_DAG','CZ','CCZ'):
            if not inspect_only and op=='CCZ' and len(qs)==3:
                counts['ccz_examined']+=1
                a,b,t=qs;v=AND(AND(w[a],w[b]),w[t])
                form=solve(v,outcome(cond),True)
                if form is not None:
                    for key in form:
                        if not key:emit('NEG'+cond)
                        else:emit(line_for('Z' if len(key)==1 else 'CZ',key,cond))
                    counts['ccz_removed']+=1
                    counts['replacement_phase_gates']+=len(form)
                    continue
            emit(raw);continue
        # Fail closed rather than treating an unsupported gate as diagonal.
        raise ValueError('unsupported KMX operation: '+s[:200])
    assert not stack
    snapshot()
    return (out if trace is not None else [s for s in out if s]),dict(counts),sum(isinstance(v,int) for v in w)

def test():
    # c=1 => controlled swap is an ordinary swap.
    ls=['X q2','CSWAP q2 q0 q1']
    new,c,_=rewrite(ls,3,[0,1])
    assert c.get('fredkin_removed')==1 and new[-1]=='SWAP q0 q1',(new,c)
    # A redundant control on equal data is free, even when control varies.
    ls=['CX q0 q2','CSWAP q1 q0 q2']
    new,c,_=rewrite(ls,3,[0,1])
    assert new==ls[:1] and c.get('fredkin_removed')==1,(new,c)
    # Independent Fredkin has no such affine representation.
    ls=['CSWAP q0 q1 q2']
    new,c,_=rewrite(ls,3,[0,1,2])
    assert new==ls,(new,c)
    # Conditional branch where swap is forced.
    ls=['HMR q3 b0','X q2 if b0','CSWAP q2 q0 q1 if b0']
    new,c,_=rewrite(ls,4,[0,1])
    assert c.get('fredkin_as_swap')==1 and new[-1]=='SWAP q0 q1 if b0',(new,c)
    return 4

def main():
    p=argparse.ArgumentParser();p.add_argument('baseline');p.add_argument('out');p.add_argument('--promised',action='store_true');a=p.parse_args()
    checks=test();out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    b=km.Circuit.from_file(a.baseline,format='kmb')
    b.to_file(str(out/'baseline.kmx'),format='kmx')
    lines=(out/'baseline.kmx').read_text().splitlines()
    inputs=[int(m.group(1)) for s in lines if (m:=re.fullmatch(r'APPEND_TO_REGISTER q(\d+) r0',s.strip()))]
    assert len(inputs)==22 and len(set(inputs))==22
    new,counts,known=rewrite(lines,b.num_qubits,inputs,a.promised)
    (out/'invsqrt.kmx').write_text('\n'.join(new)+'\n')
    c=km.Circuit.from_file(str(out/'invsqrt.kmx'),format='kmx')
    c.to_file(str(out/'invsqrt.kmb'),format='kmb')
    def stats(x):
        s=x.operation_statistics()
        return dict(Q=x.num_qubits,ops=len(x),static_toffoli=s.num_toffoli_like,T=s.num_t_like,R=s.num_z_pow(min_clifford_hierarchy_level=4))
    receipt=dict(mode='fredkin_promise' if a.promised else 'fredkin_all_basis',
       unit_tests=checks,counts=counts,baseline=stats(b),candidate=stats(c),
       input_count=3133452 if a.promised else 1<<22,known_final_wires=known,
       baseline_sha256=hashlib.sha256(Path(a.baseline).read_bytes()).hexdigest(),
       candidate_sha256=hashlib.sha256((out/'invsqrt.kmb').read_bytes()).hexdigest())
    (out/'fredkin.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt),flush=True)
if __name__=='__main__':main()
