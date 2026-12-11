"""INV-063: affine reachable-state rewriting with symbolic branch recovery.
Exact Boolean polynomial in measurement symbols, coefficients are full input
bitplanes. Bounded complexity, fail closed for unsupported operations.
"""
import argparse, hashlib, json, re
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
def rewrite(lines,q,inputs,gaussian=False,trace=None,scoped=False,term_cap=8,degree_cap=2):
    # All 2^22 assignments, rather than a verifier sample.
    n=1<<len(inputs);mask=(1<<n)-1;x=np.arange(n,dtype=np.uint32)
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
    cached=[None]*q;hashes=[None]*q
    def snapshot():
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
                if v==0:counts['zero_product_ccx']+=1;continue
                form=affine(v,[t])
                if form is not None:
                    c,ks=form
                    if c:emit(line_for('X',[t],cond))
                    for k in ks:emit(line_for('CX',[k,t],cond))
                    change(t,v,cond);counts['affine_ccx']+=1;continue
                if not cond and not stack and isinstance(v,int) and w[t]==v and t not in inputs:
                    # Reuse INV-016/031 measurement-erasure identity. Fresh
                    # outcome is immediately corrected, for either branch.
                    emit(f'HMR q{t} b{label}');emit(f'CZ q{a} q{b} if b{label}')
                    label+=1;w[t]=0;counts['exact_measurement_erasure']+=1;continue
                change(t,v,cond)
            elif op=='SWAP':
                a,b=qs;u,v=w[a],w[b];update(a,v,cond);update(b,u,cond)
            else:
                k,a,b=qs;v=AND(w[k],XOR(w[a],w[b]))
                if v==0:counts['zero_cswap']+=1;continue
                change(a,v,cond);change(b,v,cond)
            emit(raw);continue
        if op in ('HMR','R'):
            assert len(qs)==1
            update(qs[0],0,cond)
            for name in tok[1:]:
                if re.fullmatch(r'b\d+',name):
                    if scoped and cond:
                        old=symbols[name] if name in symbols else new_symbol()
                        symbols[name]=mux(outcome(cond),old,new_symbol())
                    else:fresh(name)
            emit(raw);continue
        if op=='Z_POW':
            assert len(qs)==1 and len(tok)==3
            a=Fraction(tok[2]);v=w[qs[0]]
            if not cond and isinstance(v,int):
                if v==0:counts['zero_phase']+=1;continue
                key=hashlib.sha256(v.to_bytes((n+7)//8,'little')).digest()
                if key in parities:
                    j,oldv,angle,k=parities[key];assert oldv==v
                    angle=(angle+a)%2
                    out[j]=f'Z_POW q{k} {fmt(angle)}' if angle else ''
                    parities[key]=(j,v,angle,k);counts['equal_parity_phase_merge']+=1;continue
                parities[key]=(len(out),v,a,qs[0])
            emit(raw);continue
        if op in ('NEG','Z','S','S_DAG','T','T_DAG','CZ','CCZ'):
            if op=='CCZ' and len(qs)==3:
                a,b,t=qs;v=AND(AND(w[a],w[b]),w[t])
                if v==0:counts['zero_ccz']+=1;continue
                form=affine(v)
                # Constant-one phase would be a global phase; do not discard it.
                if form is not None and not form[0]:
                    for k in form[1]:emit(line_for('Z',[k],cond))
                    counts['affine_ccz']+=1;continue
                pairs=[(a,b),(a,t),(b,t)]
                pair=next((p for p in pairs if v is not None and AND(w[p[0]],w[p[1]])==v),None)
                if pair:
                    emit(line_for('CZ',pair,cond));counts['implied_control_ccz']+=1;continue
            emit(raw);continue
        # Fail closed rather than treating an unsupported gate as diagonal.
        raise ValueError('unsupported KMX operation: '+s[:200])
    assert not stack
    snapshot()
    return (out if trace is not None else [s for s in out if s]),dict(counts),sum(isinstance(v,int) for v in w)

def test():
    # Two distinct branch-conditioned toggles cancel exactly, even with a
    # deterministic CX between them. Overwriting the label creates a new symbol.
    lines=['CCX q0 q1 q2','CX q2 q3','CCX q0 q1 q2',
           'CCX q0 q3 q4','CCX q2 q1 q4','Z_POW q3 0.125',
           'Z_POW q3 0.125','HMR q4 b0','X q4 if b0','X q4 if b0',
           'CCX q4 q1 q5','X q4 if b0','HMR q2 b0','X q4 if b0',
           'CCX q4 q1 q5']
    out,c,_=rewrite(lines,6,[0,1])
    assert c.get('affine_ccx',0)>=2 and c.get('zero_product_ccx',0)>=2,c
    assert c['branch_recovered']==1,c
    assert 'CCX q4 q1 q5' in out
    assert 'Z_POW q3 0.25' in out
    # Construct p=a*b as u XOR v, neither source alone equals p.
    # q2=p, q3=a, q2 ^= q3; a XOR (p XOR a)=p.
    lines=['CCX q0 q1 q2','CX q0 q2','CCX q0 q1 q3']
    out,c,_=rewrite(lines,4,[0,1])
    assert c['affine_ccx']==1 and out[-2:]==['CX q0 q3','CX q2 q3'],(out,c)
    # A branch is frozen at PUSH even if its classical bit is inverted later.
    lines=['HMR q2 b0','PUSH_CONDITION if b0','X q3','BIT_INVERT b0','X q3',
           'POP_CONDITION','CCX q3 q1 q4']
    out,c,_=rewrite(lines,5,[0,1])
    assert c.get('branch_recovered')==1 and c.get('zero_product_ccx')==1,(out,c)
    # Construct p=a*b as XOR of three live wires; no one/two-wire form.
    # q2=p^a^b, so p=q2^a^b.
    lines=['CCX q0 q1 q2','CX q0 q2','CX q1 q2','CCX q0 q1 q3']
    out,c,_=rewrite(lines,4,[0,1],True)
    assert c.get('gaussian_forms')==1 and c.get('affine_ccx')==1,(out,c)
    assert all(s.startswith('CX ') for s in out[-3:]),out
    # On a hypothetical taken branch, a computed product is deterministic
    # and reusable even though the same wire is globally measurement-dependent.
    lines=['HMR q4 b0','PUSH_CONDITION if b0','CCX q0 q1 q2',
           'CX q2 q3','CCX q0 q1 q2','POP_CONDITION']
    old,oc,_=rewrite(lines,5,[0,1],True)
    new,nc,_=rewrite(lines,5,[0,1],True,scoped=True)
    assert nc.get('affine_ccx',0)>oc.get('affine_ccx',0),(old,new,oc,nc)
    assert 'CX q3 q2' in new and nc['scopes_joined']==1,(new,nc)
    # Nested scopes and a frozen condition with in-branch inversion.
    lines=['HMR q4 b0','PUSH_CONDITION if b0','BIT_INVERT b0',
           'PUSH_CONDITION if b0','X q2','POP_CONDITION',
           'POP_CONDITION','CCX q2 q1 q3']
    new,nc,_=rewrite(lines,5,[0,1],True,scoped=True)
    assert nc.get('zero_product_ccx',0)==1,(new,nc)
    return c

def main():
    p=argparse.ArgumentParser();p.add_argument('baseline');p.add_argument('out');p.add_argument('--gaussian',action='store_true');p.add_argument('--scoped',action='store_true');p.add_argument('--wide',action='store_true');a=p.parse_args()
    out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    baseline=km.Circuit.from_file(a.baseline,format='kmb')
    baseline.to_file(str(out/'baseline.kmx'),format='kmx')
    lines=(out/'baseline.kmx').read_text().splitlines()
    inputs=[int(m.group(1)) for s in lines if (m:=re.fullmatch(r'APPEND_TO_REGISTER q(\d+) r0',s.strip()))]
    assert len(inputs)==22 and len(set(inputs))==22
    print(json.dumps(dict(instruction_census=dict(Counter(s.split()[0] for s in lines if s.strip() and not s.lstrip().startswith('#'))))),flush=True)
    new,counts,known=rewrite(lines,baseline.num_qubits,inputs,a.gaussian,scoped=a.scoped,term_cap=24 if a.wide else 8,degree_cap=3 if a.wide else 2)
    (out/'invsqrt.kmx').write_text('\n'.join(new)+'\n')
    c=km.Circuit.from_file(str(out/'invsqrt.kmx'),format='kmx')
    c.to_file(str(out/'invsqrt.kmb'),format='kmb')
    def stats(c):
        s=c.operation_statistics()
        return dict(Q=c.num_qubits,ops=len(c),static_toffoli=s.num_toffoli_like,T=s.num_t_like,R=s.num_z_pow(min_clifford_hierarchy_level=4))
    receipt=dict(mode='affine_branch_frontier_rewrite',unit_test=test(),rewrites=counts,
       baseline=stats(baseline),candidate=stats(c),known_final_wires=known,
       all_basis_inputs=1<<22,baseline_sha256=hashlib.sha256(Path(a.baseline).read_bytes()).hexdigest(),
       candidate_sha256=hashlib.sha256((out/'invsqrt.kmb').read_bytes()).hexdigest())
    (out/'rewrite.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt),flush=True)
if __name__=='__main__':main()
