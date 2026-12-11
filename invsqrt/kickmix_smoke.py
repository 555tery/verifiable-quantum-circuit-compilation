"""Native Kickmix smoke check, not the full Kaggle verifier."""
import argparse, hashlib, json, math, random
from pathlib import Path
import kickmix as km
import numpy as np
N=3133452
def main():
    p=argparse.ArgumentParser()
    p.add_argument('path',type=Path);p.add_argument('--random',type=int,default=8192);p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    c=km.Circuit.from_file(str(a.path),format='kmx')
    s=c.operation_statistics()
    assert len(c.register_data['x'])==22
    c.to_file(str(a.path.with_suffix('.kmb')),format='kmb')
    q=c.num_qubits
    result=dict(test='native_kickmix_smoke',sha256=hashlib.sha256(a.path.read_bytes()).hexdigest(),num_qubits=q,num_ops=len(c),toffoli_count=s.num_toffoli_like,t_count=s.num_t_like,rotation_count=s.num_z_pow(min_clifford_hierarchy_level=4))
    result['cost_excluding_general_rotations']=q*(s.num_toffoli_like+s.num_t_like/4)
    print(json.dumps(result),flush=True)
    rng=random.Random(631)
    xs=sorted({1,N,2814,*[v for k in range(22) for v in (2**k-1,2**k,2**k+1) if 1<=v<=N],*rng.sample(range(1,N+1),a.random)})
    worst=0;worst_x=0;bad=0;dirty=0;wrong=0
    for start in range(0,len(xs),256):
        block=xs[start:start+256];sim=km.Simulator(batch_size=len(block));sim.use_same_registers_as(c);sim.clear_for_shot()
        for i,x in enumerate(block):sim.write_within_shot('x',i,x)
        sim.do(c)
        for i,x in enumerate(block):
            wrong+=sim.read_within_shot('x',i,out=int)!=x
            dirty+=any(sim.read_within_shot(km.q(j),i,out=int) for j in range(22,q))
            phase=float(sim.read_shot_phase(i))/2
            target=1/math.sqrt(x);e=abs(math.remainder(phase-target,1))*2**24/target
            bad+=e>1
            if e>worst:worst=e;worst_x=x
    result.update(shots=len(xs),bad_phases=bad,dirty_scratch=dirty,wrong_inputs=wrong,worst_error_over_tolerance=worst,worst_x=worst_x,status='PASS' if not (bad or dirty or wrong) else 'FAIL')
    a.out.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result),flush=True)
    assert result['status']=='PASS'
if __name__=='__main__':main()
