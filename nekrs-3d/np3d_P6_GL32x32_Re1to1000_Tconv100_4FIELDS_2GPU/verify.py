#!/usr/bin/env python3
import csv, pathlib, re, math
root=pathlib.Path(__file__).resolve().parent
with (root/'manifest.csv').open(newline='') as f: rows=list(csv.DictReader(f))
assert len(rows)==5, len(rows)
for row in rows:
 d=root/'cases'/row['case']; p=(d/'np3d.par').read_text(); s=(d/'run_gpu.slurm').read_text()
 def get(k): return re.search(r'(?m)^'+re.escape(k)+r'\s*=\s*([^#\n]+)',p).group(1).strip()
 re_d=int(row['Re']); n=int(get('numSteps')); dt=float(get('dt')); u=float(get('freestreamVelocity'))
 assert n==int(row['numSteps']) and abs(dt-float(row['actual_dt']))<1e-12
 assert abs(u-float(row['U_inf']))<1e-12 and abs(100*u-re_d)<1e-10
 assert get('dt') == {1:'0.8',10:'0.07',100:'0.01',500:'0.0011',1000:'0.0002'}[re_d],(re_d,get('dt'))
 assert abs(n*dt*u-100)<=0.002000001,(re_d,n,dt,u,n*dt*u)
 assert get('stopAt')=='numSteps' and get('timeStepper')=='tombo2'
 assert int(get('polynomialOrder'))==6 and float(get('viscosity'))==.02
 assert int(get('harmonicOrder'))==3 and int(get('glThetaPoints'))==32 and int(get('glPhiPoints'))==32
 assert get('cageVelocity')=='Uout-S1' and get('cagePressure')=='Pin-S1'
 assert float(get('glSampleRadiusOverA'))==1.20
 assert re.search(r'(?m)^#SBATCH --ntasks=2$',s) and re.search(r'(?m)^#SBATCH --gpus-per-node=2$',s)
 assert 'srun --mpi="$HPC_PMIX" --ntasks=2' in s
 for name in ('np3d.re2','physalis_cage_nodes.dat','np3d.udf','np3d.oudf','stage3_lamb_math.hpp'):
  assert (d/name).is_file() and (d/name).stat().st_size>0,(re_d,name)
 assert 'NPHI=32' in (d/'stage3_lamb_math.hpp').read_text()
 assert 'NMU=32' in (d/'stage3_lamb_math.hpp').read_text()
 print(f"PASS Re={re_d:4d} dt={dt:.12g} steps={n:6d} t_end={n*dt:.8g} Tconv={n*dt*u:.9g} GPUs=2")
print('PASS ALL five full-run cases')


# Four snapshots (native 0-indexed f00000..f00003, f00004 alias after successful run)
import math as _math
for _r in rows:
    _d = root/'cases'/_r['case']
    _n = int(_r['numSteps'])
    _steps = [_math.ceil(k*_n/4) for k in range(1,5)]
    _p = (_d/'np3d.par').read_text()
    _u = (_d/'np3d.udf').read_text()
    _s = (_d/'run_gpu.slurm').read_text()
    assert re.search(r'(?m)^checkpointEngine\s*=\s*nek$', _p)
    assert re.search(r'(?m)^checkpointInterval\s*=\s*-1$', _p)
    assert re.search(r'(?m)^checkpointControl\s*=\s*steps$', _p)
    assert _u.count('nrs->writeCheckpoint(time)') == 1
    for _step in _steps: assert f'tstep == {_step}' in _u
    assert 'alias.symlink_to("np3d0.f00003")' in _s
    assert "expected exactly 4 Nek field files" in _s
    print(f"PASS four fields Re={_r['Re']:>4s}: step {_steps}; f00004 is last-field alias")
