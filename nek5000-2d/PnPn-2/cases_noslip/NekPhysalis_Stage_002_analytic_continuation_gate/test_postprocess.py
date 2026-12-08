#!/usr/bin/env python3
"""Manufactured polynomial checks for geometry, vector interpolation and weights."""
from types import SimpleNamespace
import numpy as np
from numpy.polynomial.legendre import legvander
from postprocess import A, Uniform, bf_volume, div
x=np.array([-1.,0.,1.]);nodes=np.stack(np.meshgrid(x,x),axis=-1)
lo=np.array([-72*A,0.]);ij=np.array([(i,j) for i in range(160) for j in range(40)])
elo=lo+ij*A;xy=elo[:,None,None,:]+A/2*(nodes[None]+1)
z,r=xy[...,0],xy[...,1]
values=np.stack([z,r,2*z+3*r,4*z-5*r,6*z*z+r],axis=-1)
inv=np.linalg.inv(legvander(x,2));coef=np.einsum('aj,ejik,bi->eabk',inv,values,inv,optimize=True)
f=SimpleNamespace(lo=xy.min((1,2)),hi=xy.max((1,2)),xy=xy,nodes=x,n=3,coef=coef)
s=Uniform(f);rng=np.random.default_rng(20261208);pt=lo+rng.random((1000,2))*A*np.array([160,40]);z,r=pt.T
ref=np.c_[2*z+3*r,4*z-5*r,6*z*z+r,np.tile([2,3,4,-5],(len(pt),1))]
e=float(np.max(abs(s.sample(pt)-ref)));assert e<1e-10,e
# one affine BF-like cell, exact quadrature integral and gradient
b=SimpleNamespace(n=3,coef=coef[[1]])
pt2,v,w,j=bf_volume(b,6);z,r=pt2.T;err=float(np.max(abs(v-np.c_[2*z+3*r,4*z-5*r,6*z*z+r,np.tile([2,3,4,-5],(len(pt2),1))])));assert err<1e-10,err
expected=np.pi*((2*A)**2-A*A)*A;assert abs(w.sum()-expected)<1e-15
print('manufactured uniform sampling max error:',e,'BF volume interpolation max error:',err,'volume error:',abs(w.sum()-expected))
# Exact uploaded Stage001 failure values: geometry-only precision check.
from postprocess import coordinate_tol
expected=np.array([[-.36,0],[.44,.2]])
actual=np.array([[-.36000001430511525,0],[.4399999976158147,.20000000298023224]])
assert np.all(abs(actual-expected)<=coordinate_tol(expected))
wrong=actual.copy();wrong[0,0]-=1e-5
assert np.any(abs(wrong-expected)>coordinate_tol(expected))
print('Uploaded Stage001 BF bounds regression PASS; material mismatch rejected')
