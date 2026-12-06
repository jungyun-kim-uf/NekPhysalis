"""Original Physalis scalar products on exterior shells, then a radial bias model.

The d^2 intercept is a testable asymptotic estimator, not a new exact Lamb
solution, not a BF fit, and not a proven finite-Re correction.
"""
import numpy as np
from model_O import rule, extract
CASES = {
    "T1_TWO_SHELL": (1.14,1.20),
    "T2_FOUR_SHELL": (1.14,1.16,1.18,1.20),
}
def radial_weights(q):
    q=np.asarray(q,float)
    X=np.c_[np.ones(len(q)),(q-1)**2]
    w=np.linalg.pinv(X)[0]
    if not (abs(w.sum()-1)<1e-12 and abs(w@X[:,1])<1e-12):
        raise RuntimeError("invalid radial weights")
    return w

def sampled_coeff(f,q,qe=16):
    m,w=rule(q,qe)
    d=f.affine_sample(q*np.c_[m,np.sqrt(1-m*m)])
    return extract(q,m,w,d)
