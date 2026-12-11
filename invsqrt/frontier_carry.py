"""INV-068: fuse clean AND/copy/measurement carry gadgets, then pack.
Source-motivated by v155 _fc2_parity_carry (weight-4 output).
Local exact verification on all states with clean ancilla and both outcomes.
"""
import argparse,hashlib,json,re
from collections import Counter
from pathlib import Path
import kickmix as km
from frontier_affine import rewrite
from frontier_pack import allocate,refs,opcode

def parse(line):
    s=line.split('#',1)[0].split()
    if not s:return None
    op=s[0];cond=None
    if 'if' in s:
        i=s.index('if');assert i==len(s)-2
        cond=s[-1];s=s[:i]
    return op,tuple(int(x[1:]) for x in s[1:] if re.fullmatch(r'q\d+',x)),cond,tuple(x for x in s[1:] if re.fullmatch(r'b\d+',x))

def emit(op,*qs):return ' '.join([op]+['q'+str(q) for q in qs])

def certify(old,new,t,label):
    # All arbitrary local initial data words, only t is fixed zero.
    # Treat a measurement bit as independent; verify both phase signs.
    qs=sorted(set(q for line in old+new for q in refs(line)))
    if len(qs)>13:return False
    data=[q for q in qs if q!=t];n=1<<len(data);mask=(1<<n)-1
    w0={t:0}
    for i,q in enumerate(data):
        block=(1<<(1<<i))-1
        v=0
        for start in range(1<<i,n,2<<i):v|=block<<start
        w0[q]=v
    def run(lines,m):
        w=w0.copy();phase=0;depth=[];seen=False
        for line in lines:
            p=parse(line)
            if p is None:continue
            op,a,cond,b=p
            if cond not in (None,label):return None
            if op=='PUSH_CONDITION':
                if cond!=label or not seen:return None
                depth.append(m);continue
            if op=='POP_CONDITION':
                if not depth:return None
                depth.pop();continue
            if (cond is not None and not seen):return None
            if not all(depth) or cond is not None and not m:continue
            if op=='X':w[a[0]]^=mask
            elif op=='CX':w[a[1]]^=w[a[0]]
            elif op=='CCX':w[a[2]]^=w[a[0]]&w[a[1]]
            elif op=='SWAP':w[a[0]],w[a[1]]=w[a[1]],w[a[0]]
            elif op=='HMR':
                if a!=(t,) or b!=(label,) or seen:return None
                if m:phase^=w[t]
                w[t]=0;seen=True
            elif op=='NEG':phase^=mask
            elif op=='Z':phase^=w[a[0]]
            elif op=='CZ':phase^=w[a[0]]&w[a[1]]
            elif op=='CCZ':phase^=w[a[0]]&w[a[1]]&w[a[2]]
            else:return None
        if depth:return None
        return w,phase
    for m in (0,1):
        a,b=run(old,m),run(new,m)
        if a is None or b is None or a!=b:return False
    return True

def fuse(lines,trace,limit=28):
    zeros={}
    for start,zero,groups,depth in trace:
        if not depth:zeros[start]=zero
    positions={}
    for i,line in enumerate(lines):
        for b in re.findall(r'\bb\d+\b',line.split('#',1)[0]):
            positions.setdefault(b,[]).append(i)
    counts=Counter();out=[];i=0
    while i<len(lines):
        p=parse(lines[i])
        if p is None or p[0]!='CCX' or p[2] is not None:
            out.append(lines[i]);i+=1;continue
        a,b,t=p[1]
        if not (zeros.get(i,0)>>t&1):
            out.append(lines[i]);i+=1;continue
        counts['clean_and_starts']+=1
        # Find a single nonlinear compute followed by affine gates and its HMR.
        affine=set();candidate=[];copies=0;j=i+1;label=None
        while j<len(lines) and j-i<=limit:
            v=parse(lines[j])
            if v is None:j+=1;continue
            op,qs,cond,bs=v
            if cond is not None:break
            if op=='HMR' and qs==(t,) and len(bs)==1:
                label=bs[0];break
            if op=='X' and qs==(t,):affine.symmetric_difference_update({-1})
            elif op=='CX' and qs[1]==t:affine.symmetric_difference_update({qs[0]})
            elif op=='CX' and qs[0]==t:
                y=qs[1]
                if y in (a,b) or y in affine:break
                candidate.append(emit('CCX',a,b,y));copies+=1
                for q in sorted(affine):
                    candidate.append(emit('X',y) if q==-1 else emit('CX',q,y))
                if copies>1:break
            elif op in ('X','CX','SWAP') and t not in qs:
                candidate.append(lines[j])
            else:break
            j+=1
        if label is None or copies!=1 or positions[label][0]!=j:
            out.append(lines[i]);i+=1;continue
        # Include every use of this fresh label and the matching POPs.
        end=positions[label][-1]+1
        if end-j>limit:
            out.append(lines[i]);i+=1;continue
        d=0
        for s in lines[j+1:end]:
            op=opcode(s)
            if op=='PUSH_CONDITION':d+=1
            if op=='POP_CONDITION':d-=1
        while d>0 and end<len(lines) and end-j<=limit:
            op=opcode(lines[end])
            if op=='PUSH_CONDITION':d+=1
            if op=='POP_CONDITION':d-=1
            end+=1
        if d or end-j>limit:
            out.append(lines[i]);i+=1;continue
        # Keep unconditional affine frame changes outside the correction;
        # remove only the fresh outcome's phase correction.
        ok=True;d=0
        for s in lines[j+1:end]:
            v=parse(s)
            if v is None:continue
            op,qs,cond,bs=v
            if op=='PUSH_CONDITION':
                if cond!=label:ok=False;break
                d+=1;continue
            if op=='POP_CONDITION':d-=1;continue
            if op in ('Z','CZ','CCZ','NEG') and (cond==label or d):continue
            if op in ('X','CX','SWAP') and not cond and not d and t not in qs:candidate.append(s);continue
            ok=False;break
        if not ok or d:
            out.append(lines[i]);i+=1;continue
        counts['candidate_gadgets']+=1
        if not certify(lines[i:end],candidate,t,label):
            counts['rejected_by_truth_table']+=1;out.append(lines[i]);i+=1;continue
        counts['fused_carries']+=1
        counts['old_ops']+=end-i;counts['new_ops']+=len(candidate)
        out.extend(candidate);i=end
    return out,dict(counts)

def test():
    # A direct product and a majority frame, as in the source carry.
    samples=[
      ['CCX q0 q1 q3','CX q3 q4','HMR q3 b0','CZ q0 q1 if b0'],
      ['CCX q0 q1 q3','CX q2 q3','CX q3 q4','CX q2 q3','HMR q3 b0','PUSH_CONDITION if b0','CZ q0 q1','POP_CONDITION'],
      ['CCX q0 q1 q3','CX q3 q4','HMR q3 b0','CZ q0 q2 if b0']]
    for i,ls in enumerate(samples):
        new,c=fuse(ls,[(0,1<<3,[],0)])
        if i<2:assert c.get('fused_carries')==1,(ls,new,c)
        else:assert c.get('rejected_by_truth_table')==1,(ls,new,c)
    return 3

def main():
    p=argparse.ArgumentParser();p.add_argument('baseline');p.add_argument('out');p.add_argument('--pack',action='store_true');a=p.parse_args()
    checks=test();out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    b=km.Circuit.from_file(a.baseline,format='kmb')
    b.to_file(str(out/'baseline.kmx'),format='kmx')
    lines=(out/'baseline.kmx').read_text().splitlines()
    inputs=[int(m.group(1)) for s in lines if (m:=re.fullmatch(r'APPEND_TO_REGISTER q(\d+) r0',s.strip()))]
    assert len(inputs)==22 and len(set(inputs))==22
    trace=[]
    old,rw,_=rewrite(lines,b.num_qubits,inputs,False,trace)
    # Scope/offset proof belongs to precisely this emitted list.
    new,counts=fuse(old,trace)
    packing={}
    if a.pack:
        trace=[]
        new,rw2,_=rewrite(new,b.num_qubits,inputs,False,trace)
        new,packing,peak=allocate(new,trace,inputs,False)
    (out/'invsqrt.kmx').write_text('\n'.join(new)+'\n')
    c=km.Circuit.from_file(str(out/'invsqrt.kmx'),format='kmx')
    c.to_file(str(out/'invsqrt.kmb'),format='kmb')
    def stats(x):
        s=x.operation_statistics()
        return dict(Q=x.num_qubits,ops=len(x),static_toffoli=s.num_toffoli_like,T=s.num_t_like,R=s.num_z_pow(min_clifford_hierarchy_level=4))
    receipt=dict(mode='carry_fusion_packed' if a.pack else 'carry_fusion',unit_tests=checks,
        counts=counts,rewrites=rw,packing=packing,baseline=stats(b),candidate=stats(c),
        baseline_sha256=hashlib.sha256(Path(a.baseline).read_bytes()).hexdigest(),
        candidate_sha256=hashlib.sha256((out/'invsqrt.kmb').read_bytes()).hexdigest())
    (out/'carry-fusion.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt),flush=True)
if __name__=='__main__':main()
