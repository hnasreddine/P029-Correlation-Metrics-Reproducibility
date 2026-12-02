"""Finite-difference illustrations, not interval-certified bounds or proof."""
import numpy as np
from scipy.linalg import eigh_tridiagonal
from math import acosh

def calc(m2,lam,beta,L,n):
    h=2*L/(n+1); x=np.linspace(-L+h,L-h,n)
    e,u=eigh_tridiagonal(1/h**2+.5*m2*x*x+lam*x**4,np.full(n-1,-.5/h**2),select='i',select_range=(0,39))
    v=(x*x)@(u*u)
    w=np.zeros_like(e); w[0]=1
    if np.isfinite(beta): w=np.exp(-beta*(e-e[0]));w/=w.sum()
    return float(v@w),float((e[1]-e[0])**2)
for m2,lam,J,beta in [(0.,1.,.4,np.inf),(-1.,4.,.5,np.inf),(1.,1.,.6,2.)]:
    for L,n in [(8.,1599),(10.,3999)]:
        v,r01=calc(m2,lam,beta,L,n); b=m2+4*lam*v
        print(f'm2={m2:g} lambda={lam:g} J={J:g} beta={beta:g} L={L:g} n={n} v={v:.8f} b={b:.8f} 2J={2*J:.3f} H_axis={acosh(b/(2*J)) if b>2*J else float("nan"):.8f} gap01sq={r01:.8f}')
