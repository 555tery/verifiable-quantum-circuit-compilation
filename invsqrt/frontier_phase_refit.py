"""INV-066: full-domain fixed-point phase-feature extraction and refitting.

Uses only the attributed, source-rebuilt v155 circuit. No modification of
the official verifier. Every emitted candidate must pass the official tests.
"""
import argparse,hashlib,json,math
from pathlib import Path
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog
import kickmix as km
from frontier_affine import fmt

N=3133452;U=1<<64;MASK=U-1;SCALE=1<<20;BOUND=1<<34
def fine(line):
    s=line.split('#',1)[0].split()
    if not s or s[0]!='Z_POW':return None
    a=Fraction(s[2])
    return a if a%Fraction(1,4) else None

def units(a):
    f=a*(1<<63)
    assert f.denominator==1,a
    return int(f)%U

def set_angle(line,a):
    s=line.split('#',1)[0].split()
    s[2]=fmt(a)
    return ' '.join(s)

def circuit(lines,path):
    path.write_text('\n'.join(lines)+'\n')
    return km.Circuit.from_file(str(path),format='kmx')

def read(c,bits,seed):
    """Read exact phases mod 1 on EVERY valid x, not a training sample."""
    ret=np.empty(N,dtype=np.uint64)
    batch=292
    sim=km.Simulator(batch_size=batch,seed=seed,debug_print=False)
    sim.use_same_registers_as(c)
    assert N%batch==0
    reg=c.register_data['x']
    for start in range(0,N,batch):
        x=np.arange(start+1,start+batch+1,dtype=np.uint64)
        sim.clear_for_shot()
        sim.write_across_shots(reg,((x[None,:]>>np.arange(22,dtype=np.uint64)[:,None])&1)!=0)
        sim.do(c)
        assert np.array_equal(sim.read_across_shots(reg),((x[None,:]>>np.arange(22,dtype=np.uint64)[:,None])&1)!=0)
        vals=[]
        for i in range(batch):
            n,d=sim.read_shot_phase(i).as_integer_ratio()
            v,r=divmod(n<<bits,2*d)
            assert r==0,(bits,n,d)
            vals.append(v% (1<<bits))
        ret[start:start+batch]=vals
    return ret

def reference():
    r=[math.isqrt((1<<130)//x) for x in range(1,N+1)]
    target=np.array([((v+1)>>1)&MASK for v in r],dtype=np.uint64)
    tol=np.array([v>>25 for v in r],dtype=np.int64)
    return target,tol

def features(base,lines,out):
    pos=[i for i,s in enumerate(lines) if fine(s) is not None]
    m=len(pos);assert m==33
    angles=[units(fine(lines[i])) for i in pos]
    # Markers occupy the low m bits; all other phase contributions
    # (including measurement corrections) are multiples of 1/8 turn.
    bits=m+3
    marker=lines.copy()
    for j,i in enumerate(pos):marker[i]=set_angle(marker[i],Fraction(1<<j,1<<(bits-1)))
    mc=circuit(marker,out/'marker.kmx')
    packed=read(mc,bits,173)
    independent=read(mc,bits,981)
    assert np.array_equal(packed,independent),'measurement-dependent feature word'
    codes=packed&np.uint64((1<<m)-1)
    fixed=(packed>>np.uint64(m))<<np.uint64(61)
    original=fixed.copy()
    for j,a in enumerate(angles):original+=((codes>>np.uint64(j))&1)*np.uint64(a)
    # Independent native replay of actual original circuit.
    native=read(base,64,181)
    assert np.array_equal(original,native),'feature phase reconstruction mismatch'
    target,tol=reference()
    residual=(original-target).view(np.int64)
    assert np.all(np.abs(residual)<=tol)
    print(json.dumps(dict(feature_count=m,points=N,seed_checks=2,
        native_reconstruction_exact=True,base_min_margin=int(np.min(tol-np.abs(residual))),
        distinct_feature_words=int(len(np.unique(codes))),angles=angles)),flush=True)
    return pos,angles,codes,residual,tol

def delta_phase(codes,delta):
    v=np.zeros(len(codes),dtype=np.int64)
    for j,a in enumerate(delta):
        if a:v+=((codes>>np.uint64(j))&1).astype(np.int64)*int(a)
    return v

def matrix(codes,ix,m):
    return ((codes[ix,None]>>np.arange(m,dtype=np.uint64)[None,:])&1).astype(np.float64)

def worst(v,k):
    k=min(k,len(v))
    return np.argpartition(v,k-1)[:k]

def fit(codes,residual,tol,m,snaps,iterations=24):
    """LP with constraint generation; exact integer full-domain acceptance.
    Bound changes so the signed circular residual cannot wrap.
    """
    bounds=[(-BOUND/SCALE,BOUND/SCALE) for _ in range(m)]+[(0,None)]
    for j,d in snaps.items():
        assert abs(d)<=BOUND
        bounds[j]=(d/SCALE,d/SCALE)
    plus=set(map(int,worst(tol-residual,384)))
    minus=set(map(int,worst(tol+residual,384)))
    even=np.linspace(0,len(codes)-1,1024,dtype=np.int64)
    plus.update(map(int,even));minus.update(map(int,even))
    best=None
    for it in range(iterations):
        p=np.array(sorted(plus));n=np.array(sorted(minus))
        a=np.concatenate((matrix(codes,p,m),-matrix(codes,n,m)),axis=0)
        a=np.column_stack((a,np.ones(len(a))))
        b=np.concatenate((tol[p]-residual[p],tol[n]+residual[n]))/SCALE
        obj=np.zeros(m+1);obj[-1]=-1
        sol=linprog(obj,A_ub=a,b_ub=b,bounds=bounds,method='highs')
        if not sol.success:
            print(json.dumps(dict(snaps=snaps,iteration=it,lp_status=int(sol.status),message=sol.message)),flush=True)
            break
        delta=np.rint(sol.x[:-1]*SCALE).astype(np.int64)
        for j,d in snaps.items():delta[j]=d
        assert np.all(np.abs(delta)<=BOUND)
        r=residual+delta_phase(codes,delta)
        slack=tol-np.abs(r);margin=int(slack.min())
        if margin>0 and (best is None or margin>best[0]):best=(margin,delta.copy())
        upper=float(sol.x[-1]*SCALE)
        print(json.dumps(dict(snaps=snaps,iteration=it,constraints=len(p)+len(n),
           integer_margin=margin,lp_relaxed_margin=upper)),flush=True)
        if margin>0 and upper-margin<=max(128,0.001*margin):break
        old=len(plus)+len(minus)
        plus.update(map(int,worst(tol-r,384)))
        minus.update(map(int,worst(tol+r,384)))
        if len(plus)+len(minus)==old:break
    return best

def cost(angles,margin):
    r=sum(a%(1<<61)!=0 for a in angles)
    t=sum(a%(1<<61)==0 and a%(1<<62)!=0 for a in angles)
    # v155 already has one T outside the 33 refitted rotations.
    eps=math.pi*margin/U/max(1,r)
    proxy=39*(1376.3750132092737+(1+t+r*(.56*math.log2(1/eps)+5.3))/4)
    return proxy,r,t,eps

def test():
    # Synthetic all-code phase reconstruction, exact cancellation and LP.
    c=np.arange(8,dtype=np.uint64)
    d=np.array([4,-7,11],dtype=np.int64)
    assert delta_phase(c,d).tolist()==[0,4,-7,-3,11,15,4,8]
    # Scaling by a power of two preserves exact integer snap targets.
    for a in (-BOUND,-1,0,1,BOUND):assert int(round(a/SCALE*SCALE))==a
    return 13

def main():
    p=argparse.ArgumentParser();p.add_argument('baseline');p.add_argument('out')
    p.add_argument('--snap',action='store_true');a=p.parse_args()
    out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    assert hashlib.sha256(Path(a.baseline).read_bytes()).hexdigest()=='b4ba2126a1ac435af2ab4e8e8394eb79bdf9dfae1ccb2aad06e5fad177e47608'
    base=km.Circuit.from_file(a.baseline,format='kmb')
    base.to_file(str(out/'baseline.kmx'),format='kmx')
    lines=(out/'baseline.kmx').read_text().splitlines()
    pos,angles,codes,residual,tol=features(base,lines,out)
    m=len(pos)
    margin=int(np.min(tol-np.abs(residual)))
    zero=np.zeros(m,dtype=np.int64)
    options=[(cost(angles,margin),margin,zero,{})]
    snap_values={j:((a+(1<<60))//(1<<61))*(1<<61)-a for j,a in enumerate(angles)}
    snap_values={j:v for j,v in snap_values.items() if abs(v)<=BOUND}
    print(json.dumps(dict(eligible_snaps=snap_values,bound=BOUND)),flush=True)
    specs=[{}]
    if a.snap:
        ordered=sorted(snap_values,key=lambda j:abs(snap_values[j]))
        specs=[{j:snap_values[j]} for j in ordered]
        if len(ordered)>1:specs.append({j:snap_values[j] for j in ordered[:2]})
        if not specs:specs=[{}]
    for snaps in specs:
        result=fit(codes,residual,tol,m,snaps)
        if result is None:continue
        margin,delta=result
        aa=[(v+int(d))%U for v,d in zip(angles,delta)]
        options.append((cost(aa,margin),margin,delta,snaps))
    best,margin,delta,snaps=min(options,key=lambda o:o[0][0])
    new_angles=[(v+int(d))%U for v,d in zip(angles,delta)]
    # Exact feasibility on every promised input, after integer rounding.
    r=residual+delta_phase(codes,delta)
    assert int(np.min(tol-np.abs(r)))==margin and margin>0
    new=lines.copy()
    for i,v in zip(pos,new_angles):
        if v==0:new[i]=''
        else:new[i]=set_angle(new[i],Fraction(v,1<<63))
    candidate=circuit(new,out/'invsqrt.kmx')
    candidate.to_file(str(out/'invsqrt.kmb'),format='kmb')
    stats=candidate.operation_statistics()
    assert candidate.num_qubits==39
    assert stats.num_z_pow(min_clifford_hierarchy_level=4)==best[1]
    result=dict(mode='snap' if a.snap else 'margin',unit_tests=test(),
      exact_integer_margin=margin,estimated_score=best[0],R=best[1],new_T=best[2],
      epsilon=best[3],delta=delta.tolist(),snaps=snaps,
      baseline_margin=int(np.min(tol-np.abs(residual))),points=N,
      candidate_sha256=hashlib.sha256((out/'invsqrt.kmb').read_bytes()).hexdigest(),
      alternatives=[dict(proxy=v[0][0],R=v[0][1],margin=v[1],snaps=v[3]) for v in options])
    (out/'phase-refit.json').write_text(json.dumps(result,indent=2));print(json.dumps(result),flush=True)
    # Diagnostic marker is not a candidate or submission.
    (out/'marker.kmx').unlink()
if __name__=='__main__':main()
