"""Prospective synthetic power audit. Never reads confirmation geometry/outcomes."""
import time
START_CPU, START_WALL = time.process_time(), time.perf_counter()
import hashlib
import json
import math
from pathlib import Path
from statistics import NormalDist
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
PILOT = REPO / "experiments/peak_guard_holdout"
Z = NormalDist().inv_cdf(.975)


def beta_fraction(a,b,x):
    qab=a+b; qap=a+1; qam=a-1; tiny=1e-300
    c=1.; d=1-qab*x/qap
    if abs(d)<tiny:d=tiny
    d=1/d; h=d
    for m in range(1,501):
        m2=2*m
        aa=m*(b-m)*x/((qam+m2)*(a+m2))
        d=1+aa*d
        if abs(d)<tiny:d=tiny
        c=1+aa/c
        if abs(c)<tiny:c=tiny
        d=1/d;h*=d*c
        aa=-(a+m)*(qab+m)*x/((a+m2)*(qap+m2))
        d=1+aa*d
        if abs(d)<tiny:d=tiny
        c=1+aa/c
        if abs(c)<tiny:c=tiny
        d=1/d;ratio=d*c;h*=ratio
        if abs(ratio-1)<3e-14:return h
    raise ArithmeticError('Incomplete beta did not converge')


def regularized_beta(x,a,b):
    if x<=0:return 0.
    if x>=1:return 1.
    term=math.exp(math.lgamma(a+b)-math.lgamma(a)-math.lgamma(b)+a*math.log(x)+b*math.log1p(-x))
    if x<(a+1)/(a+b+2):return term*beta_fraction(a,b,x)/a
    return 1-term*beta_fraction(b,a,1-x)/b


def t_two_sided(t,df):
    return regularized_beta(df/(df+t*t),df/2,.5)


def critical_t(df):
    left,right=0.,16.
    for _ in range(70):
        mid=(left+right)/2
        if t_two_sided(mid,df)>.05:left=mid
        else:right=mid
    return (left+right)/2


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def estimate(b, c, m):
    """b,c arrays (...,16); paired within-stratum sample variance, no pooling."""
    dh = (b-c)/m
    sh2 = (b+c-m*dh*dh)/(m-1)
    delta = np.mean(dh, axis=-1)
    variance = np.sum(sh2/(256*m), axis=-1)
    se = np.sqrt(np.maximum(0, variance))
    z = np.divide(delta, se, out=np.zeros_like(delta, dtype=float), where=se>0)
    return delta, se, z


def wilson(k, n):
    p=k/n; den=1+Z*Z/n
    center=(p+Z*Z/(2*n))/den
    half=Z*math.sqrt(p*(1-p)/n+Z*Z/(4*n*n))/den
    return [center-half, center+half]


def simulate(n, q, profile, delta=.03, reps=100000, seed=206120600):
    m=n//16
    qh=np.zeros(16); dh=np.zeros(16)
    if profile=="homogeneous": qh[:]=q; dh[:]=delta
    elif profile=="uniform_four": qh[4:8]=4*q; dh[4:8]=4*delta
    elif profile=="pilot_two": qh[[4,7]]=8*q; dh[[4,7]]=8*delta
    elif profile=="null_cancellation":
        qh[4:8]=.25; dh[4:6]=.2; dh[6:8]=-.2
    else: raise ValueError(profile)
    if np.max(qh)>1 or np.any(qh<np.abs(dh)): return None
    target=float(dh.mean())
    probs=np.stack([(qh+dh)/2,(qh-dh)/2,1-qh],axis=-1)
    rng=np.random.default_rng(seed)
    sample=rng.multinomial(m,probs,size=(reps,16))
    d,se,z=estimate(sample[:,:,0],sample[:,:,1],m)
    critical=critical_t(m-1)
    reject=np.abs(z)>critical
    lower=d-critical*se; upper=d+critical*se
    # Zero estimated variance must not be treated as an infinitely precise CI.
    lower=np.where(se>0,lower,-1);upper=np.where(se>0,upper,1)
    count=int(np.sum(reject & (d>0))) if target>0 else int(np.sum(reject))
    return dict(N=n,m=m,q_mean=float(qh.mean()),delta_true=target,profile=profile,
                replications=reps,seed=seed,critical_t=critical,df=m-1,
                probability=count/reps,mc95=wilson(count,reps),
                ci_coverage=float(np.mean((lower<=target)&(upper>=target))),
                qh=qh.tolist(),delta_h=dh.tolist())


def main():
    assert abs(critical_t(1)-12.7062047361747)<1e-9
    assert abs(critical_t(2)-4.30265272974946)<1e-9
    assert abs(t_two_sided(1,1)-.5)<1e-12
    lock=json.loads((PILOT/"freeze.json").read_text())
    for rel,digest in lock["tracked_sha256"].items():
        assert sha(REPO/rel)==digest
        assert sha(PILOT/lock["snapshots"][rel])==digest
    pilot=json.loads((PILOT/"analysis.json").read_text())
    assert [pilot[k] for k in ["both","peak_only","guard_only","neither"]]==[53,4,0,7]
    records=[];i=0
    for n in [544,896,1024]:
        for q in [.03,.05,.0625,.08,.10,.125,.15]:
            for profile in ["homogeneous","uniform_four","pilot_two"]:
                rec=simulate(n,q,profile,seed=206120600+i);i+=1
                if rec:records.append(rec)
        print('POWER_DESIGN_COMPLETED_N',n,flush=True)
    null=[]
    for q in [.03,.0625,.10,.15]:
        for profile in ["homogeneous","uniform_four","pilot_two"]:
            rec=simulate(1024,q,profile,delta=0,seed=206130600+i);i+=1
            if rec:null.append(rec)
    null.append(simulate(1024,.0625,"null_cancellation",delta=0,seed=206130699))
    planned=[r for r in records if r["N"]==1024 and r["q_mean"]<=.10000001]
    passed=all(r["mc95"][0]>=.8 for r in planned) and all(r["mc95"][1]<=.0525 for r in null)
    zbeta=NormalDist().inv_cdf(.8)
    analytic=[dict(q=q,delta=.03,N_approx=math.ceil((Z*math.sqrt(q)+zbeta*math.sqrt(q-.03**2))**2/.03**2))
              for q in [.03,.05,.0625,.08,.10,.125,.15]]
    result=dict(status="DESIGN_PASS" if passed else "DESIGN_FAIL_STOP_BEFORE_BATCH",
                primary="two-sided stratified paired-mean t-Wald test, conservative df=min(n_h-1); nominal alpha .05",
                estimand="equal 1/16 mixture over family x n of E[Y_peak-Y_guard]",
                primary_ci="same stratified within-stratum variance; delta +- t_df(.975)*SE, df=min(n_h-1), clipped [-1,1]; zero SE -> [-1,1] and p=1",
                target_power=.8,target_true_delta=.03,design_discordance_upper=.10,
                nominal_pilot_discordance=4/64,selected_N=1024 if passed else None,
                limitations="80% conditional on declared discordance scenarios; not guaranteed for q=.125 or .15 or every unknown heterogeneous distribution; simulation is not a finite-sample validity proof",
                power=records,null_calibration=null,analytic_matched_binomial_reference=analytic,
                max_null_type1_mc_upper=max(r["mc95"][1] for r in null),
                minimum_planned_power_mc_lower=min(r["mc95"][0] for r in planned),
                cpu_seconds=time.process_time()-START_CPU,wall_seconds=time.perf_counter()-START_WALL,
                design_code_sha256=sha(Path(__file__)),numpy=np.__version__)
    (HERE/"design.json").write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({k:v for k,v in result.items() if k not in ("power","null_calibration","analytic_matched_binomial_reference")},indent=2))


if __name__=="__main__":main()
