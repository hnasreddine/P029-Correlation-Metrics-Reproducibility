import mpmath as mp
import numpy as np
from scipy.linalg import eigh
from numpy.polynomial.hermite import hermgauss
from itertools import product
mp.mp.dps=70

# Test A: exact three-site summation with rational atomic probabilities;
# endpoints Bernoulli and Blume-Capel with k4 negative, intermediate ±1,±2
atoms=[([-1,1],[mp.mpf('0.5')]*2), ([-2,-1,1,2],[mp.mpf('0.25')]*4), ([-1,0,1],[mp.mpf('.25'),mp.mpf('.5'),mp.mpf('.25')])]
m2=[]
for vals, probs in atoms:
 m2.append(sum(mp.mpf(v)**2*p for v,p in zip(vals,probs)))
kx=sum(mp.mpf(v)**4*p for v,p in zip(*atoms[0]))-3*m2[0]**2
kz=sum(mp.mpf(v)**4*p for v,p in zip(*atoms[2]))-3*m2[2]**2
mu=[sum(mp.mpf(v)**m*p for v,p in zip(*atoms[1])) for m in [2,4,6]]
coef=kx*kz*(mu[0]*mu[2]-mu[1]**2)/36
scoef=coef/(m2[0]*m2[2]*mu[0]**2)

def exact(t):
 sums=[mp.mpf(0)]*5
 for ix,x in enumerate(atoms[0][0]):
  for iy,y in enumerate(atoms[1][0]):
   for iz,z in enumerate(atoms[2][0]):
    w=atoms[0][1][ix]*atoms[1][1][iy]*atoms[2][1][iz]*mp.exp(t*(x*y+y*z))
    for j,obs in enumerate([1,x*y,y*z,x*z,y*y]): sums[j]+=w*obs
 Z,xy,yz,xz,yy=sums
 xy,yz,xz,yy=[v/Z for v in [xy,yz,xz,yy]]
 d=xz*yy-xy*yz
 slack=mp.log(xz*yy/(xy*yz))
 return d,slack
print('SIXTH_ORDER predicted coefficient delta:',mp.nstr(coef,18),'; predicted slack t4:',mp.nstr(scoef,18))
for t in ['0.18','0.09','0.045','0.0225']:
 d,s=exact(mp.mpf(t))
 print('t=',t,'delta/t6=',mp.nstr(d/mp.mpf(t)**6,18),'slack/t4=',mp.nstr(s/mp.mpf(t)**4,18))

# Test B: random exactly solvable quantum harmonic 3 and 4 spatial sites, arbitrary imaginary times
rng=np.random.default_rng(11019)
worst=10
viol=0
for trial in range(100):
 n=int(rng.choice([2,3,4])); J=rng.uniform(0.03,0.45,(n,n));J=np.triu(J,1);J+=J.T
 V=np.diag(1.2+np.sum(J,axis=1)+rng.uniform(.5,1.4,n))-J
 lam,vec=eigh(V)
 beta=float(rng.choice([0.7,2.5,7.0]))
 def K(x,y):
  i,ti=x;j,tj=y
  s=abs(ti-tj);s=min(s,beta-s)
  return (vec[i,:]*vec[j,:] * np.cosh((beta/2-s)*np.sqrt(lam)) / (2*np.sqrt(lam)*np.sinh(beta/2*np.sqrt(lam)))).sum()
 for k in range(20):
  p=[(int(rng.integers(n)),float(rng.uniform(0,beta))) for _ in range(3)]
  x,y,z=p;dv=K(x,z)*K(y,y)-K(x,y)*K(y,z)
  worst=min(worst,dv)
  if dv< -1e-12:viol+=1
print('HARMONIC 2000 triples: violations=',viol,'minimum absolute product defect=',worst)

# Test C: finite Trotter classical 2-site x 3-time ring with quartic U, direct Gauss-Hermite grid 6^6=46656
nodes,ws=hermgauss(6)
# quadrature for Lebesgue at y=sqrt(2)*node, Jacobian cancel common factor
coords=np.stack(np.meshgrid(*([nodes]*6),indexing='ij'),axis=-1).reshape(-1,6)*np.sqrt(2)
iidx=np.stack(np.meshgrid(*([np.arange(6)]*6),indexing='ij'),axis=-1).reshape(-1,6)
ww=np.prod(ws[iidx],axis=1)
beta=1.7;t=beta/3;J=.22
S=coords.reshape(-1,2,3)
a0=.9;quart=.23
potential=.5*a0*np.sum(S*S,axis=(1,2))+quart*np.sum(S**4,axis=(1,2))-J*np.sum(S[:,0,:]*S[:,1,:],axis=1)
kin=np.sum((S-np.roll(S,1,axis=2))**2,axis=(1,2))/(2*t)
weights=ww*np.exp(-t*potential-kin+.5*np.sum(coords*coords,axis=1))
weights/=weights.sum()
C=np.einsum('k,ki,kj->ij',weights,coords,coords)
viol=0;minimum=1e5
for i,j,k in product(range(6),repeat=3):
 dd=C[i,k]*C[j,j]-C[i,j]*C[j,k]
 if i!=j and j!=k and i!=k:
  minimum=min(minimum,dd)
 if dd<-1e-10:viol+=1
print('QUARTIC TROTTER grid 2 spatial x 3 temporal (6 Gauss nodes/dim): violations=',viol,'min defect (distinct triples)',minimum)
