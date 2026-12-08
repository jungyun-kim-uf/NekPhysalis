#!/usr/bin/env python3
"""Create a new U1 case from verified Stage15U FAST sources. Never edits source case."""
import argparse, hashlib, pathlib, shutil, sys
P=pathlib.Path
EXPECTED={
 'src/stage14p_coarse.f90':'3d441e6d09f322f65cac900d907c57423f456248edfa331c6a4630b7e31cbf05',
 'src/stage14o_pre.f90':'0a84872de56edaf63baf9bf43d869998473d35a6d99228d993ddec9ddd2abf85',
 'src/solver_session.f90':'8961ecb17d6f6701f929b2a6ef17e3e8de2716fa1cdc43be7cea6fd96c2d918b',
 'select_candidate.py':'b35b2a08a87c96b64bb9bc1f52a9a5e805997f6086c5018d0220d594e0103fde',
 'set.slurm':'162c53a3058a2446b5e42b76ac3b79e7c7591302200f90a948b19f47cc025815',
 'submit_p8.sh':'f426e1b4dcee17ae3239dfec09e08a50da2e633acc5f2bff9685a076c4688378',
}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def replace(s,old,new):
 if s.count(old)!=1:raise ValueError(f'Expected unique anchor: {old!r}, found {s.count(old)}')
 return s.replace(old,new,1)

def patch_coarse(s):
 s=replace(s,' integer :: n=0',' integer :: n=0\n logical :: compact=.false.\n real(real64),allocatable :: diag(:)')
 s=replace(s,' integer::nn,nl,nu',' integer::nn,nl,nu\n character(32)::mode\n integer::istat')
 s=replace(s,"error stop 'invalid permutation'\nend subroutine", "error stop 'invalid permutation'\n call get_environment_variable('PHYSALIS_U1_MODE',mode,status=istat)\n if(istat==0.and.trim(mode)/='reference')call compact_coarse(f)\nend subroutine")
 s=replace(s,' integer::i,k,j\n do i=1,f%n',' integer::i,k,j\n if(f%compact)then\n   call compact_solve(f,b)\n   return\n endif\n do i=1,f%n')
 return replace(s,'end module\n', '''! Remove only entries the original code ignored; preserve row order and division.
! Compact in-place, with temporary row pointers only (no extra full LU copy).
subroutine compact_coarse(f)
 use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
 type(coarse_factor),intent(inout)::f
 integer,allocatable::lr(:),ur(:)
 integer::i,k,j,m
 if(f%compact)return
 lr=f%li;ur=f%ui
 if(any(lr(2:)<lr(:f%n)).or.any(ur(2:)<ur(:f%n)))error stop 'nonmonotone coarse CSR'
 if(any(f%lj<1).or.any(f%lj>f%n).or.any(f%uj<1).or.any(f%uj>f%n))error stop 'coarse index range'
 allocate(f%diag(f%n));f%diag=0
 m=1
 do i=1,f%n
   f%li(i)=m
   do k=lr(i),lr(i+1)-1
     j=f%lj(k)
     if(j<i)then
       f%lj(m)=j;f%lv(m)=f%lv(k);m=m+1
     endif
   enddo
 enddo
 f%li(f%n+1)=m
 m=1
 do i=1,f%n
   f%ui(i)=m
   do k=ur(i),ur(i+1)-1
     j=f%uj(k)
     if(j==i)f%diag(i)=f%uv(k)
     if(j>i)then
       f%uj(m)=j;f%uv(m)=f%uv(k);m=m+1
     endif
   enddo
 enddo
 f%ui(f%n+1)=m
 if(any(.not.ieee_is_finite(f%diag)).or.any(abs(f%diag)<tiny(1._real64)))error stop 'invalid coarse pivot'
 f%compact=.true.
end subroutine
subroutine compact_solve(f,b)
 type(coarse_factor),intent(in)::f
 real(real64),intent(inout)::b(f%n)
 real(real64)::v(f%n),s
 integer::i,k
 do i=1,f%n
   v(f%pr(i))=b(i)
 enddo
 do i=1,f%n
   s=v(i)
   do k=f%li(i),f%li(i+1)-1
     s=s-f%lv(k)*v(f%lj(k))
   enddo
   v(i)=s
 enddo
 do i=f%n,1,-1
   s=v(i)
   do k=f%ui(i),f%ui(i+1)-1
     s=s-f%uv(k)*v(f%uj(k))
   enddo
   v(i)=s/f%diag(i)
 enddo
 do i=1,f%n
   b(i)=v(f%pc(i))
 enddo
end subroutine
end module
''')

def patch_block(s):
 s=replace(s,'use iso_fortran_env,only:real64,int64','use iso_fortran_env,only:real64,int64\nuse, intrinsic :: ieee_arithmetic, only: ieee_is_finite')
 s=replace(s,'integer::block_counts(3)=0 ! apply, Schwarz pre, inner','integer::block_counts(3)=0 ! apply, Schwarz pre, inner\ninteger::inverse_counts(3)=0 ! converged PCG, diagonal inverse, one Schwarz/coarse cycle')
 s=replace(s,' logical::fast=.false.',' logical::fast=.false.\n integer::inverse_mode=0\n real(real64),allocatable::dinv(:,:)')
 return replace(s,'end module\n','''! These are explicit alternative PRECONDITIONER actions, not new target operators.
! Exact PCG retains its original tolerance/iteration cap and failure reporting.
subroutine configure_inverse(b,mode)
 type(block),intent(inout)::b
 integer,intent(in)::mode
 integer::e,j
 real(real64)::d(b%n,b%ne),bad(1),work(1)
 b%inverse_mode=mode
 if(mode/=1)return
 ! For binary masks, the exact assembled diagonal of the existing block action.
 bad(1)=0
 if(any(b%mask/=0._real64.and.b%mask/=1._real64))bad(1)=1
 do e=1,b%ne
  do j=1,b%n
   d(j,e)=b%a(j,j,b%ia(e))*b%mask(j,e)
  enddo
 enddo
 call sum_outer_gs(b%handle,d,size(d))
 d=d*b%mask
 if(any((d<=0._real64.or..not.ieee_is_finite(d)).and.b%mask/=0._real64))bad(1)=1
 call gop(bad,work,'+  ',1)
 if(bad(1)/=0)error stop 'invalid assembled diagonal or nonbinary mask'
 allocate(b%dinv(b%n,b%ne));b%dinv=0
 where(b%mask/=0._real64)b%dinv=1._real64/d
end subroutine
subroutine apply_inverse(b,f,x,flag)
 type(block),intent(inout)::b
 real(real64),intent(in)::f(b%n,b%ne)
 real(real64),intent(out)::x(b%n,b%ne)
 integer,intent(out)::flag
 real(real64)::bad(1),work(1),r(b%n,b%ne)
 select case(b%inverse_mode)
 case(0)
  inverse_counts(1)=inverse_counts(1)+1
  call solve(b,f,x,flag)
  return
 case(1)
  inverse_counts(2)=inverse_counts(2)+1
  x=b%dinv*f
 case(2)
  inverse_counts(3)=inverse_counts(3)+1
  r=f*b%mask
  call pre(b,r,x)
 case default
  error stop 'unknown inverse mode'
 end select
 ! Approximation paths are not PCG solves. Flag means invalid output, not
 ! failure to meet a changed inner tolerance; full FGMRES gates are unchanged.
 bad(1)=0
 if(any(.not.ieee_is_finite(x)))bad(1)=1
 call gop(bad,work,'+  ',1)
 flag=0
 if(bad(1)/=0)flag=1
end subroutine
end module
''')

def patch_session(s):
 s=replace(s,'use stage14o_pre, only: block, read_block, solve, enable_fast_block, block_times, block_counts', 'use stage14o_pre, only: block, read_block, apply_inverse, configure_inverse, enable_fast_block, block_times, block_counts, inverse_counts')
 s=replace(s,'character(*),intent(in)::args(16)\ncall get_environment_variable',"character(*),intent(in)::args(16)\ncharacter(32)::u1mode\ncall get_environment_variable('PHYSALIS_U1_MODE',u1mode,status=info)\nif(info/=0)u1mode='reference'\nif(trim(u1mode)/='reference'.and.trim(u1mode)/='compact'.and.trim(u1mode)/='massdiag'.and. &\n trim(u1mode)/='pressure_cycle'.and.trim(u1mode)/='all_cycle')error stop 'unknown U1 mode'\ncall get_environment_variable")
 s=replace(s,'if(session_ready)error stop',"if(trim(perf_mode)/='triangular')error stop 'U1 requires triangular FAST architecture'\n if(session_ready)error stop")
 s=replace(s,' call enable_fast_block(bk)\nendif\nclose(iunit)', ''' call enable_fast_block(bk)
endif
select case(trim(u1mode))
case('massdiag')
 call configure_inverse(bm,1)
case('pressure_cycle')
 call configure_inverse(bm,1)
 call configure_inverse(bk,2)
case('all_cycle')
 call configure_inverse(bm,1)
 call configure_inverse(bk,2)
 call configure_inverse(bh,2)
end select
if(rank==0)print *, 'U1_INVERSE_MODE',trim(u1mode),bh%inverse_mode,bm%inverse_mode,bk%inverse_mode
close(iunit)''')
 s=replace(s,' block_times=0;block_counts=0',' block_times=0;block_counts=0;inverse_counts=0')
 s=replace(s,' session_next=step+1'," if(rank==0)write(*,'(a,1x,i0,3(1x,i0))') 'PERF_INVERSE',step,inverse_counts\n session_next=step+1")
 for arg in ['bh,a(:nuL),hu,f','bm,g0,q,f','bk,g0,w,f','bh,f0,z0,f']:
  s=replace(s,'call solve('+arg+')','call apply_inverse('+arg+')')
 return s

def prepare(base,out):
 base=base.resolve();out=out.resolve()
 if out.exists():raise FileExistsError(out)
 if base==out or base in out.parents:raise ValueError('Output must not be inside source directory')
 for f,h in EXPECTED.items():
  if sha(base/f)!=h:raise ValueError('Pinned source mismatch: '+f)
 manifest=base/'SHA256SUMS.txt'
 files=[]
 for line in manifest.read_text().splitlines():
  if not line.strip():continue
  h,name=line.split(maxsplit=1);name=name.lstrip('*');p=P(name)
  if p.is_absolute() or '..' in p.parts:raise ValueError('unsafe path')
  if not (base/p).is_file() and name=='tests.log':continue # report absent historical log; not runtime input
  if sha(base/p)!=h:raise ValueError('Base checksum mismatch: '+name)
  files.append(p)
 for p in EXPECTED:
  if P(p) not in files:raise ValueError('Pinned file missing from manifest: '+p)
 out.mkdir(parents=False)
 try:
  for p in files:
   (out/p).parent.mkdir(parents=True,exist_ok=True);shutil.copy2(base/p,out/p)
  for p,fn in [('src/stage14p_coarse.f90',patch_coarse),('src/stage14o_pre.f90',patch_block),('src/solver_session.f90',patch_session)]:
   q=out/p;q.write_text(fn(q.read_text()))
  here=P(__file__).resolve().parent
  for p in ['benchmark.slurm','analyze_u1.py','collect_u1.sh','README.md']:
   shutil.copy2(here/p,out/('README_U1.md' if p=='README.md' else p))
  # Reuse existing verified submission/fixture/restart checks; only job entry and duration change.
  p=out/'submit_p8.sh';s=p.read_text();s=replace(s,'--time=4-00:00:00 --export=ALL "${args[@]}" set.slurm','--time=12:00:00 --export=ALL "${args[@]}" benchmark.slurm');p.write_text(s)
  files += [P(x) for x in ['benchmark.slurm','analyze_u1.py','collect_u1.sh','README_U1.md']]
  (out/'SHA256SUMS.txt').write_text(''.join(f'{sha(out/p)}  {p}\n' for p in sorted(set(files))))
 except Exception:
  shutil.rmtree(out);raise
 print('Prepared new benchmark case:',out)
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('base',type=P);a.add_argument('output',type=P);x=a.parse_args();prepare(x.base,x.output)
