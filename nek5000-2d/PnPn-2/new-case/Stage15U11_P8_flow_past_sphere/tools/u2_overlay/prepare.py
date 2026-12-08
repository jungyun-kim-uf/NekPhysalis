#!/usr/bin/env python3
"""Pinned FAST overlay; only preconditioner and its initial guess change."""
from pathlib import Path
import argparse, shutil
from base_tools import EXPECTED, sha, replace, patch_block
HERE=Path(__file__).resolve().parent
MODES=('reference','kernels','cycle','local','local_predict')

def block_patch(s):
 s=patch_block(s)
 s=replace(s,'integer::inverse_counts(3)=0','integer::inverse_counts(4)=0')
 s=replace(s,'case default\n  error stop \'unknown inverse mode\'','''case(3)
  inverse_counts(4)=inverse_counts(4)+1
  call local_inverse(b,f,x)
 case default
  error stop 'unknown inverse mode' ''')
 return replace(s,'end module\n','''! One-level weighted additive Schwarz without the coarse solve.
! This is an approximate inverse used ONLY inside outer FGMRES.
subroutine local_inverse(b,r,z)
 type(block),intent(in)::b
 real(real64),intent(in)::r(b%n,b%ne)
 real(real64),intent(out)::z(b%n,b%ne)
 real(real64)::t0
 t0=block_now()
 call grouped_matmul(b%inv,b%gi,b%sqrtmask*r,z,.false.)
 z=b%sqrtmult*z
 block_times(3)=block_times(3)+block_now()-t0;t0=block_now()
 call sum_outer_gs(b%handle,z,size(z))
 block_times(6)=block_times(6)+block_now()-t0
 z=z*b%mask
end subroutine
end module
''')

def session_patch(s):
 s=replace(s,'use stage14_tensor_gs,only: outer_init','use stage14_tensor_gs,only: outer_init,outer_div_only,outer_grad_only')
 s=replace(s,'use stage14o_pre, only: block, read_block, solve, enable_fast_block, block_times, block_counts','use stage14o_pre, only: block, read_block, apply_inverse, configure_inverse, enable_fast_block, block_times, block_counts, inverse_counts')
 s=replace(s,"character(16)::perf_mode='legacy'","""character(16)::perf_mode='legacy'
character(32)::u2mode='reference'
logical::u2kernels=.false.,u2predict=.false.,u2direct=.false.
integer::u2correction=0
real(real64)::u2cross=0,u2port=0
""")
 s=replace(s,'character(*),intent(in)::args(16)\ncall get_environment_variable', '''character(*),intent(in)::args(16)
call get_environment_variable('PHYSALIS_U2_MODE',u2mode,status=info)
if(info/=0)u2mode='reference'
select case(trim(u2mode))
case('reference')
case('kernels','cycle','local','local_predict')
 u2kernels=.true.
case default
 error stop 'unknown U2 mode'
end select
u2predict=trim(u2mode)=='local_predict'
call get_environment_variable''')
 s=replace(s,'if(session_ready)error stop',"if(trim(perf_mode)/='triangular')error stop 'U2 requires FAST triangular'\n if(session_ready)error stop")
 s=replace(s,' call enable_fast_block(bk)\nendif\nclose(iunit)', ''' call enable_fast_block(bk)
endif
select case(trim(u2mode))
case('cycle')
 call configure_inverse(bm,1)
 call configure_inverse(bk,2)
 call configure_inverse(bh,2)
 u2correction=3
case('local','local_predict')
 call configure_inverse(bm,1)
 call configure_inverse(bk,2)
 call configure_inverse(bh,3)
 u2correction=3
end select
if(rank==0)print *, 'U2_MODE',trim(u2mode),bh%inverse_mode,bm%inverse_mode,bk%inverse_mode,u2correction
close(iunit)''')
 s=replace(s,'call raw_action(known,tmp)\nreplay=', 'if(u2kernels)call audit_u2_kernels()\ncall raw_action(known,tmp)\nreplay=')
 s=replace(s,' block_times=0;block_counts=0',' block_times=0;block_counts=0;inverse_counts=0;u2cross=0;u2port=0')
 s=replace(s,'session_next=step+1'," if(rank==0)write(*,'(a,1x,i0,4(1x,i0))') 'U2_INVERSES',step,inverse_counts\n block_values=0;block_values(1:2)=[u2cross,u2port]\n call comm_max(block_values)\n if(rank==0)write(*,'(a,1x,i0,2(1x,es16.8))') 'U2_KERNEL_TIMES',step,block_values(1:2)\n session_next=step+1")
 s=replace(s,'integer f\nzu=0;zp=0','integer f,oldmode\nreal(real64)::t0\nzu=0;zp=0')
 for arg in ['bh,a(:nuL),hu,f','bm,g0,q,f','bk,g0,w,f']:
  s=replace(s,'call solve('+arg+')','call apply_inverse('+arg+')')
 s=replace(s,'call outer_apply(C%out,hu,zp,f0,g0,.02_real64,1._real64,375._real64,0,.true.)', '''t0=perf_now()
if(u2kernels)then
 call outer_div_only(C%out,hu,g0)
else
 call outer_apply(C%out,hu,zp,f0,g0,.02_real64,1._real64,375._real64,0,.true.)
endif
u2cross=u2cross+perf_now()-t0''')
 s=replace(s,'call outer_apply(C%out,zu,q,f0,g0,.02_real64,1._real64,375._real64,0,.true.)\ncall solve(bh,f0,z0,f);failures=failures+f', '''t0=perf_now()
if(u2kernels)then
 call outer_grad_only(C%out,q,f0)
else
 call outer_apply(C%out,zu,q,f0,g0,.02_real64,1._real64,375._real64,0,.true.)
endif
u2cross=u2cross+perf_now()-t0
oldmode=bh%inverse_mode
if(u2correction/=0)bh%inverse_mode=u2correction
call apply_inverse(bh,f0,z0,f);failures=failures+f
bh%inverse_mode=oldmode''')
 s=replace(s,'call raw_action(v,w)\nrv=r(:nx)-w(:nx)', '''t0=perf_now()
if(u2direct)then
 call exterior_to_patch(C,v(nx+1:nx+nuL),v(nx+nuL+1:),w(:nx))
else
 call raw_action(v,w)
endif
u2port=u2port+perf_now()-t0
rv=r(:nx)-w(:nx)''')
 # Residual-minimizing projection of warm residual, not a changed equation.
 s=replace(s,'if(ieee_is_finite(err).and.err<best)guess=g\n endif','''if(ieee_is_finite(err).and.err<best)then
   guess=g;best=err
  endif
  if(u2predict)then
   call scaled_action(warm,r);r=rhs-r
   call wdots(recycle_ax(:,:recycle_n),r,h(:recycle_n))
   g=warm+matmul(recycle_x(:,:recycle_n),h(:recycle_n))
   call scaled_action(g,r);r=rhs-r
   err=wdot(r,r)
   if(ieee_is_finite(err).and.err<best)guess=g
  endif
 endif''')
 return replace(s,'end module\n', '''! Runtime audit against the unchanged full operator, including real port maps.
subroutine audit_u2_kernels()
 real(real64)::u0(nuL),p0(npL),f0(nuL),p1(npL),f1(nuL),p2(npL),z0(nuL),zp(npL),x0(nx),x1(nx),x2(nx),errs(3)
 integer::k
 logical::ok
 call audit_port_labels(C,ok)
 u2direct=ok
 if(rank==0)print *, 'U2_PORT_DIRECT',u2direct
 ! If the label contract is not met, retain the original reaction evaluation.
 z0=0;zp=0;x0=0
 do k=1,2
  if(k==1)then
   u0=known(nx+1:nx+nuL)*C%out%mu;p0=known(nx+nuL+1:)*C%out%mp
  else
   u0=sin(real(reshape(lu(:,lo:hi),[nuL]),real64))*C%out%mu
   p0=cos(real(reshape(lp(:,lo:hi),[npL]),real64))*C%out%mp
  endif
  call outer_apply(C%out,u0,zp,f0,p1,.02_real64,1._real64,375._real64,0,.true.)
  call outer_div_only(C%out,u0,p2)
  errs(1)=maxval(abs(p1-p2))/max(1._real64,maxval(abs(p1)))
  call outer_apply(C%out,z0,p0,f0,p1,.02_real64,1._real64,375._real64,0,.true.)
  call outer_grad_only(C%out,p0,f1)
  errs(2)=maxval(abs(f0-f1))/max(1._real64,maxval(abs(f0)))
  call coupled_apply(C,x0,u0,p0,x1,f0,p1,375._real64)
  if(u2direct)then
   call exterior_to_patch(C,u0,p0,x2)
  else
   x2=x1
  endif
  errs(3)=maxval(abs(x1-x2))/max(1._real64,maxval(abs(x1)))
  call comm_max(errs)
  if(rank==0)print *, 'U2_KERNEL_AUDIT',k,errs
  if(any(.not.ieee_is_finite(errs)).or.maxval(errs)>5.e-12_real64)error stop 'U2 kernel audit failed'
 enddo
end subroutine
end module
''')

def prepare(base,out):
 base=base.resolve();out=out.resolve()
 if out.exists() or base in out.parents:raise ValueError('use a fresh directory outside original case')
 for f,h in EXPECTED.items():
  if sha(base/f)!=h:raise ValueError('pinned source mismatch '+f)
 files=[]
 for line in (base/'SHA256SUMS.txt').read_text().splitlines():
  if not line.strip():continue
  h,n=line.split(maxsplit=1);p=Path(n.lstrip('*'))
  if p.is_absolute() or '..' in p.parts:raise ValueError('unsafe manifest')
  if not (base/p).is_file() and str(p)=='tests.log':continue
  if sha(base/p)!=h:raise ValueError('base checksum mismatch '+str(p))
  files.append(p)
 for name in list(EXPECTED)+['src/stage14_tensor_gs.f90','src/stage14_coupled_gs.f90']:
  if Path(name) not in files:raise ValueError('missing source '+name)
 # Additional exact hashes from the committed FAST manifest.
 for name,h in {'src/stage14_tensor_gs.f90':'cd440d29e5a776bc8bbe35f957f7a6dc2737cb7a643206bd24aac992f9074a8b','src/stage14_coupled_gs.f90':'127d7cd1c168898f320db4175d9ea1bb62008b0c9b1567709ab5e916c389cdf3'}.items():
  if sha(base/name)!=h:raise ValueError('pinned source mismatch '+name)
 out.mkdir()
 try:
  for p in files:
   (out/p).parent.mkdir(parents=True,exist_ok=True);shutil.copy2(base/p,out/p)
  for p,fn in [('src/stage14o_pre.f90',block_patch),('src/solver_session.f90',session_patch)]:
   q=out/p;q.write_text(fn(q.read_text()))
  for p,inc in [('src/stage14_tensor_gs.f90','u2_kernels.inc'),('src/stage14_coupled_gs.f90','u2_port.inc')]:
   q=out/p;q.write_text(replace(q.read_text(),'end module\n',(HERE/inc).read_text()+'end module\n'))
  for p in ['benchmark.slurm','analyze_u2.py','collect_u2.sh','README.md']:
   dest='README_U2.md' if p=='README.md' else p;shutil.copy2(HERE/p,out/dest);files.append(Path(dest))
  p=out/'submit_p8.sh';p.write_text(replace(p.read_text(),'--time=4-00:00:00 --export=ALL "${args[@]}" set.slurm','--time=12:00:00 --export=ALL "${args[@]}" benchmark.slurm'))
  (out/'SHA256SUMS.txt').write_text(''.join(f'{sha(out/p)}  {p}\n' for p in sorted(set(files))))
 except Exception:
  shutil.rmtree(out);raise
 print('Prepared',out)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('base',type=Path);p.add_argument('output',type=Path);a=p.parse_args();prepare(a.base,a.output)
