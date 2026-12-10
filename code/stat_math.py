"""Student probabilities and quantiles from the original project design, unchanged."""
import math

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
