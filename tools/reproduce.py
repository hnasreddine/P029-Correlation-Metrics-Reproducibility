#!/usr/bin/env python3
"""Recompute all recorded scientific checks; nonzero exit on any failure."""
import argparse,csv,json,math,re,subprocess,sys,platform
from pathlib import Path
from importlib.metadata import version
if sys.flags.optimize: raise SystemExit('Run without Python optimization: numerical assertions must be active')
R=Path(__file__).resolve().parents[1]; CODE=R/'REPRODUCIBILITY/code'
sys.path.insert(0,str(CODE))
from classical_checks import run
from oscillator_crosscheck import run as crosscheck, CASES

def check_results(r):
    def finite(x):
        if isinstance(x,float): assert math.isfinite(x)
        elif isinstance(x,dict):
            for v in x.values(): finite(v)
        elif isinstance(x,list):
            for v in x: finite(v)
    finite(r); assert r['status']=='PASS'
    c=r['classical']; disc=c['discrete_counterexample']
    for k,x in zip(('Kxz','Kxy','Kyz','Kyy','relative_defect'),(.0525697743,.1052586070,1.5990253635,3.1537742055,-.0149602892)):
        assert abs(disc[k]-x)<1e-9
    assert disc['relative_defect']<0 and c['response_ratio_test']=='PASS'
    h=c['higher_cumulant']; assert abs(h['predicted']-1/36)<1e-14
    assert [v['t'] for v in h['rows']]==[.04,.02,.01,.005]
    for v in h['rows']:
        assert abs(v['relative_error']-abs(v['defect_over_t8']/h['predicted']-1))<1e-12
    errors=[v['relative_error'] for v in h['rows']]; assert 0<=errors[-1]<.002 and all(a>b for a,b in zip(errors,errors[1:]))
    smooth=c['smooth_counterexamples']; assert [(x['lambda'],x['delta'],x['t']) for x in smooth]==[(.1,.2,.5),(.01,.02,.4),(.001,.01,.3)]
    assert all(x['defect']<0 for x in smooth)
    g=r['regression']; assert g['harmonic_violations']==g['trotter_violations']==0
    assert abs(g['predicted_sixth_order']-.125)<1e-14 and abs(g['predicted_slack']-.04)<1e-14
    assert 0<=g['sixth_order_relative_error']<.005 and 0<=g['slack_relative_error']<.005
    assert len(r['oscillator_rows'])==6
    old=list(csv.DictReader((R/'REPRODUCIBILITY/reference/table_1_original.csv').open()))
    refs=list(csv.DictReader((R/'REPRODUCIBILITY/reference/table_1.csv').open()))
    rows=r['crosscheck_rows']; assert len(rows)==len(refs)==len(old)==3
    for i,(v,ref,prior,case) in enumerate(zip(rows,refs,old,CASES)):
        a,b=r['oscillator_rows'][2*i:2*i+2]
        for x in (a,b,v): assert (x['m2'],x['lambda'],x['J'],x['beta'])==case
        assert (a['L'],a['n'],b['L'],b['n'])==(8.,1599,10.,3999)
        assert abs(a['H_axis']-b['H_axis'])<3.1e-5
        for k in ('v','b','H_axis'): assert abs(b[k]-float(prior[k]))<=5.1e-6
        assert abs(v['fd3999']-b['v'])<5.1e-9
        assert abs(v['v']-(4*v['fd7999']-v['fd3999'])/3)<1e-12
        assert abs(v['basis80']-v['basis120'])<1e-9 and abs(v['v']-v['basis120'])<1e-8 and abs(v['fd9599_60']-v['fd7999'])<1e-8
        assert abs(v['b']-v['m2']-4*v['lambda']*v['v'])<1e-12
        assert v['b']>2*v['J'] and v['m2']<=2*v['J']
        assert abs(v['H_axis']-math.acosh(v['b']/(2*v['J'])))<1e-12
        for k in ('m2','lambda','J','beta'): assert float(v[k])==float(ref[k])
        for k in ('v','b','H_axis'): assert f"{v[k]:.5f}"==ref[k]

def check_recorded_files(r,out):
    for name,rows in [('convergence.csv',r['oscillator_rows']),('crosscheck.csv',r['crosscheck_rows'])]:
        with (out/name).open() as f: recorded=list(csv.DictReader(f))
        assert len(recorded)==len(rows)
        for a,b in zip(recorded,rows):
            assert set(a)==set(b)
            for k,v in b.items(): assert a[k]==str(v)
    with (out/'table_1.csv').open() as f: recorded=list(csv.DictReader(f))
    assert len(recorded)==3
    for a,b in zip(recorded,r['crosscheck_rows']):
        for k in ('m2','lambda','J','beta'): assert float(a[k])==float(b[k])
        for k in ('v','b','H_axis'): assert a[k]==f"{b[k]:.5f}"
    reg=(out/'independent_checks.py.txt').read_text(); osc=(out/'r9_oscillator_examples.py.txt').read_text()
    vals=re.findall(r'delta/t6= ([\d.eE+-]+) slack/t4= ([\d.eE+-]+)',reg); assert len(vals)==4
    x,y=map(float,vals[-1]); g=r['regression']
    assert abs(abs(x/g['predicted_sixth_order']-1)-g['sixth_order_relative_error'])<1e-14
    assert abs(abs(y/g['predicted_slack']-1)-g['slack_relative_error'])<1e-14
    assert int(re.search(r'HARMONIC 2000 triples: violations=\s*(\d+)',reg)[1])==g['harmonic_violations']
    assert int(re.search(r'QUARTIC TROTTER .*violations=\s*(\d+)',reg)[1])==g['trotter_violations']
    for label,tol in [('minimum absolute product defect=',1e-12),('min defect (distinct triples)',1e-10)]:
        value=float(reg.split(label,1)[1].split()[0]); assert math.isfinite(value) and value>=-tol
    parsed=[{k:(v if k=='beta' else int(v) if k=='n' else float(v)) for k,v in (part.split('=') for part in line.split())} for line in osc.splitlines()]
    assert parsed==r['oscillator_rows']

def calc(out):
    out.mkdir(parents=True,exist_ok=True)
    def script(name):
        p=subprocess.run([sys.executable,str(CODE/name)],check=True,text=True,capture_output=True,timeout=120)
        (out/(name+'.txt')).write_text(p.stdout);return p.stdout
    reg=script('independent_checks.py'); osc=script('r9_oscillator_examples.py')
    pred=re.search(r'delta: ([\d.]+) ; predicted slack t4: ([\d.]+)',reg)
    rows=re.findall(r'delta/t6= ([\d.eE+-]+) slack/t4= ([\d.eE+-]+)',reg)
    assert pred and len(rows)==4
    p,q=map(float,pred.groups()); assert abs(p-.125)<1e-14 and abs(q-.04)<1e-14
    x,y=map(float,rows[-1]); hv=int(re.search(r'HARMONIC 2000 triples: violations=\s*(\d+)',reg)[1]); tv=int(re.search(r'QUARTIC TROTTER .*violations=\s*(\d+)',reg)[1])
    a=[]
    for line in osc.splitlines():
        d={k:(v if k=='beta' else int(v) if k=='n' else float(v)) for k,v in (part.split('=') for part in line.split())};a.append(d)
    r={'status':'PASS','scope':'numerical examples and regression checks only; not proof certification','environment':{'python':platform.python_version(),**{k:version(k) for k in ['numpy','scipy','mpmath']}},'classical':run(),'regression':{'predicted_sixth_order':p,'predicted_slack':q,'sixth_order_relative_error':abs(x/p-1),'slack_relative_error':abs(y/q-1),'harmonic_violations':hv,'trotter_violations':tv},'oscillator_rows':a,'crosscheck_rows':crosscheck()}
    check_results(r)
    (out/'verification_report.json').write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
    with (out/'convergence.csv').open('w') as f:
        w=csv.DictWriter(f,lineterminator='\n',fieldnames=list(a[0]));w.writeheader();w.writerows(a)
    with (out/'crosscheck.csv').open('w') as f:
        w=csv.DictWriter(f,lineterminator='\n',fieldnames=list(r['crosscheck_rows'][0]));w.writeheader();w.writerows(r['crosscheck_rows'])
    with (out/'table_1.csv').open('w') as f:
        keys=['m2','lambda','J','beta','v','b','H_axis'];w=csv.DictWriter(f,lineterminator='\n',fieldnames=keys);w.writeheader();w.writerows({k:(f'{v[k]:.5f}' if k in ['v','b','H_axis'] else v[k]) for k in keys} for v in r['crosscheck_rows'])
    check_recorded_files(r,out)
    print('P029 REPRODUCTION PASS — all selected numerical checks')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,default=R/'REPRODUCIBILITY/generated');p.add_argument('--precomputed',action='store_true');args=p.parse_args()
    if args.precomputed:
        out=R/'REPRODUCIBILITY/data';r=json.loads((out/'verification_report.json').read_text());check_results(r);check_recorded_files(r,out);print('P029 PRECOMPUTED PASS — recorded results, not recomputation')
    else:
        out=args.output.resolve(); generated=(R/'REPRODUCIBILITY/generated').resolve()
        if (out==R or R in out.parents) and out!=generated: raise SystemExit('Output must be generated/ or outside the release tree')
        calc(out)
