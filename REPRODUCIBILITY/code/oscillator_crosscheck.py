"""Independent Hermite-basis diagonalization and same-domain mesh extrapolation."""
import math
import numpy as np
from scipy.linalg import eigh, eigh_tridiagonal
CASES=((0.,1.,.4,'inf'),(-1.,4.,.5,'inf'),(1.,1.,.6,'2'))
def variance(e,u,q2,beta):
    weights=np.zeros(len(e)); weights[0]=1
    if beta!='inf':
        weights=np.exp(-float(beta)*(e-e[0])); weights/=weights.sum()
    return float(q2@weights)
def fd(m,lam,beta,L,n,k=40):
    h=2*L/(n+1); x=np.linspace(-L+h,L-h,n)
    e,u=eigh_tridiagonal(1/h**2+.5*m*x*x+lam*x**4,np.full(n-1,-.5/h**2),select='i',select_range=(0,k-1))
    return variance(e,u,(x*x)@(u*u),beta)
def basis(m,lam,beta,n):
    # Project q^2 and q^4 only AFTER forming them in an enlarged basis.
    N=n+4; w=2.; a=np.diag(np.sqrt(np.arange(1,N)),1); q=(a+a.T)/np.sqrt(2*w)
    q2=q@q; q4=q2@q2
    H=(np.diag(w*(np.arange(N)+.5))+.5*(m-w*w)*q2+lam*q4)[:n,:n]
    e,u=eigh(H)
    return variance(e,u,np.einsum('ij,ij->j',u,q2[:n,:n]@u),beta)
def run():
    rows=[]
    for m,l,j,beta in CASES:
        coarse=fd(m,l,beta,10.,3999); fine=fd(m,l,beta,10.,7999)
        v=(4*fine-coarse)/3
        wider=fd(m,l,beta,12.,9599,60)
        a,b=basis(m,l,beta,80),basis(m,l,beta,120)
        assert abs(a-b)<1e-9 and abs(v-b)<1e-8 and abs(wider-fine)<1e-8
        eff=m+4*l*v
        rows.append({'m2':m,'lambda':l,'J':j,'beta':beta,'fd3999':coarse,'fd7999':fine,'fd9599_60':wider,'basis80':a,'basis120':b,'v':v,'b':eff,'H_axis':math.acosh(eff/(2*j))})
    return rows
