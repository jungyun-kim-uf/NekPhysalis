#!/usr/bin/env python3
"""Compile actual hash-verified block source with a serial shared-node stub."""
import pathlib, tempfile, subprocess, sys, hashlib
p=pathlib.Path(__file__).resolve().parent;sys.path.insert(0,str(p.parent))
from prepare import block_patch,EXPECTED
from base_tools import patch_coarse
for f,key in [('original_block.f90','src/stage14o_pre.f90'),('original_coarse.f90','src/stage14p_coarse.f90')]:assert hashlib.sha256((p/f).read_bytes()).hexdigest()==EXPECTED[key]
stub='''module stage14_dist_assembly
use iso_fortran_env,only:real64
contains
subroutine sum_outer_gs(handle,x,n)
integer::handle,n
real(real64)::x(n),v
if(n/=4)error stop 'unexpected stub size'
v=x(2)+x(3);x(2)=v;x(3)=v
end subroutine
end module
subroutine gop(x,w,op,n)
use iso_fortran_env,only:real64
integer n
real(real64)::x(n),w(n)
character(*)::op
! serial identity reduction
end subroutine
'''
program='''program test
use iso_fortran_env,only:real64
use stage14o_pre
implicit none
type(block)::b
real(real64)::f(2,2),x(2,2),y(2,2),expected(2,2),z(2,2)
integer::flag
b%n=2;b%ne=2;b%nc=1;b%ng=1;b%handle=1
allocate(b%a(2,2,1),b%inv(2,2,1),b%pr(2,1,1),b%mult(2,2),b%mask(2,2))
b%ia=[1,1];b%iv=[1,1];b%ip=[1,1];b%ids=reshape([1,1],[1,2])
b%a(:,:,1)=reshape([2._real64,.2_real64,.2_real64,3._real64],[2,2])
b%inv(:,:,1)=reshape([3._real64,-.2_real64,-.2_real64,2._real64],[2,2])/5.96_real64
b%pr=1;b%mult=reshape([1._real64,.5_real64,.5_real64,1._real64],[2,2]);b%mask=1;b%mask(2,2)=0
b%cf%n=1;b%cf%pr=[1];b%cf%pc=[1];b%cf%li=[1,2];b%cf%lj=[1];b%cf%lv=[1._real64]
b%cf%ui=[1,2];b%cf%uj=[1];b%cf%uv=[4._real64]
call compact_coarse_local()
call enable_fast_block(b)
f=reshape([2._real64,5._real64,5._real64,9._real64],[2,2])
call configure_inverse(b,1);call apply_inverse(b,f,x,flag)
expected=reshape([1._real64,1._real64,1._real64,0._real64],[2,2])
if(flag/=0.or.maxval(abs(x-expected))>1e-15_real64)error stop 'diag inverse'
call configure_inverse(b,2);call apply_inverse(b,f,x,flag);call pre(b,f*b%mask,y)
if(flag/=0.or.maxval(abs(x-y))/=0)error stop 'cycle inverse'
if(x(2,2)/=0.or.abs(x(2,1)-x(1,2))>1e-15_real64)error stop 'cycle masks/conformity'
call configure_inverse(b,0);call apply_inverse(b,f,x,flag);call apply(b,x,z)
if(flag/=0.or.norm2(z-f*b%mask)/norm2(f*b%mask)>0.01_real64)error stop 'original solve'
call configure_inverse(b,3);call apply_inverse(b,f,x,flag)
! independent hand assembly of the one-level weighted Schwarz inverse.
expected(:,1)=sqrt(b%mult(:,1))*matmul(b%inv(:,:,1),sqrt(b%mult(:,1))*b%mask(:,1)*f(:,1))
expected(:,2)=sqrt(b%mult(:,2))*matmul(b%inv(:,:,1),sqrt(b%mult(:,2))*b%mask(:,2)*f(:,2))
expected(2,1)=expected(2,1)+expected(1,2);expected(1,2)=expected(2,1)
expected=expected*b%mask
if(flag/=0.or.maxval(abs(x-expected))>1e-15_real64)error stop 'local inverse'
if(any(inverse_counts/=[1,1,1,1]))error stop 'count mismatch'
print *, 'U2_LOCAL_SCHWARZ_PASS' 
print *, 'BLOCK_DIAG_CYCLE_PCG_SERIAL_PASS',norm2(z-f*b%mask)/norm2(f*b%mask)
contains
subroutine compact_coarse_local()
use stage14p_coarse,only:compact_coarse
call compact_coarse(b%cf)
end subroutine
end program
'''
with tempfile.TemporaryDirectory() as d:
 d=pathlib.Path(d);(d/'coarse.f90').write_text(patch_coarse((p/'original_coarse.f90').read_text()));(d/'block.f90').write_text(block_patch((p/'original_block.f90').read_text()));(d/'stub.f90').write_text(stub);(d/'test.f90').write_text(program)
 subprocess.run(['gfortran','-O2','-fcheck=all','-ffpe-trap=invalid,zero,overflow','-ffree-line-length-none','coarse.f90','stub.f90','block.f90','test.f90','-o','test'],cwd=d,check=True)
 subprocess.run([str(d/'test')],cwd=d,check=True)
