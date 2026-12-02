"""Finite atomic enumeration, perturbative limits, and smooth-chain quadrature."""
from itertools import product
import mpmath as mp
from scipy.integrate import quad
from math import exp, sqrt
mp.mp.dps=80

def law(xs,ps):
    return [(mp.mpf(x),mp.mpf(p)) for x,p in zip(xs,ps)]
ISING=law([-1,1],['.5','.5'])
MID=law([-2,-1,1,2],['.25']*4)
RARE=law([-1,0,1],['.01','.98','.01'])
ZERO4=law([-1,0,1],[mp.mpf(1)/6,mp.mpf(2)/3,mp.mpf(1)/6])

def moments(xlaw,ylaw,zlaw,t):
    t=mp.mpf(t); a=[mp.mpf(0)]*5
    for (x,px),(y,py),(z,pz) in product(xlaw,ylaw,zlaw):
        w=px*py*pz*mp.exp(t*y*(x+z))
        for i,f in enumerate([1,x*z,x*y,y*z,y*y]): a[i]+=w*f
    kxz,kxy,kyz,kyy=(v/a[0] for v in a[1:])
    defect=kxz*kyy-kxy*kyz
    return kxz,kxy,kyz,kyy,defect,defect/(kxy*kyz)

def response_ratio(l,h):
    h=mp.mpf(h); return sum(x*p*mp.exp(h*x) for x,p in l)/(h*sum(p*mp.exp(h*x) for x,p in l))

def smooth(lam,delta,t):
    # Integrate y,z analytically within each Gaussian-mixture component.
    # Conditional on x, E[y]=t*x/D, E[z]=v*t^2*x/D, Var(y)=1/D,
    # Cov(y,z)=v*t/D, with D=1-v*t^2. Remaining x density is quartic.
    sums=[0.]*5
    for v in [1-delta,1+delta]:
        D=1-v*t*t
        if D<=0: raise ValueError('non-normalizable')
        A=(t*t/D-1)/2
        def w(x):return exp(-lam*x**4+A*x*x)/sqrt(D)
        z0=2*quad(w,0,float('inf'),epsabs=1e-12,epsrel=1e-12)[0]
        z2=2*quad(lambda x:x*x*w(x),0,float('inf'),epsabs=1e-12,epsrel=1e-12)[0]
        vals=[z0,v*t*t*z2/D,t*z2/D,v*t*z0/D+v*t**3*z2/D**2,z0/D+t*t*z2/D**2]
        sums=[a+b for a,b in zip(sums,vals)]
    kxz,kxy,kyz,kyy=[x/sums[0] for x in sums[1:]]
    return kxz*kyy-kxy*kyz

def run():
    kxz,kxy,kyz,kyy,d,rel=moments(RARE,MID,ISING,1)
    expected=[.0525697743,.1052586070,1.5990253635,3.1537742055,-.0149602892]
    assert max(abs(float(x)-y) for x,y in zip([kxz,kxy,kyz,kyy,rel],expected))<1e-9 and d<0
    assert response_ratio(RARE,1)<response_ratio(RARE,2)
    assert response_ratio(ISING,1)>response_ratio(ISING,2)
    assert moments(ISING,MID,ISING,1)[4]>0
    # p=3, q=2: endpoint with vanishing fourth cumulant, nonzero sixth.
    moment=lambda l,n:sum(p*x**n for x,p in l)
    v=moment(ZERO4,2); k4=moment(ZERO4,4)-3*v*v
    k6=moment(ZERO4,6)-15*moment(ZERO4,4)*v+30*v**3
    assert abs(k4)<mp.mpf('1e-75') and k6<0
    k4z=moment(ISING,4)-3*moment(ISING,2)**2
    coef=k6*k4z*(moment(MID,2)*moment(MID,8)-moment(MID,6)*moment(MID,4))/(mp.factorial(5)*mp.factorial(3))
    rows=[]
    for t in ['0.04','0.02','0.01','0.005']:
        v8=moments(ZERO4,MID,ISING,t)[4]/mp.mpf(t)**8
        rows.append({'t':float(t),'defect_over_t8':float(v8),'relative_error':float(abs(v8/coef-1))})
    assert rows[-1]['relative_error']<2e-3 and rows[-1]['relative_error']<rows[0]['relative_error']
    smooth_rows=[{'lambda':l,'delta':d,'t':t,'defect':smooth(l,d,t)} for l,d,t in [(.1,.2,.5),(.01,.02,.4),(.001,.01,.3)]]
    assert all(r['defect']<0 for r in smooth_rows)
    return {'discrete_counterexample':{'Kxz':float(kxz),'Kxy':float(kxy),'Kyz':float(kyz),'Kyy':float(kyy),'relative_defect':float(rel)},'response_ratio_test':'PASS','higher_cumulant':{'predicted':float(coef),'rows':rows},'smooth_counterexamples':smooth_rows}
