from pathlib import Path
import itertools
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data" / "processed"

def table(name):
    p = DATA / f"{name}.csv"
    if not p.exists():
        raise FileNotFoundError(p)
    return pd.read_csv(p)

def bh_fdr(p):
    p=np.asarray(p,dtype=float)
    out=np.full(p.shape,np.nan)
    ok=np.isfinite(p)
    vals=p[ok]
    if len(vals)==0: return out
    order=np.argsort(vals); ranked=vals[order]
    q=ranked*len(ranked)/np.arange(1,len(ranked)+1)
    q=np.minimum.accumulate(q[::-1])[::-1]
    q=np.clip(q,0,1)
    temp=np.empty_like(q); temp[order]=q
    out[ok]=temp
    return out

def spearman_exact_label_permutation(x,y):
    x=np.asarray(x,float); y=np.asarray(y,float)
    obs=stats.spearmanr(x,y).statistic
    vals=[]
    for yp in itertools.permutations(y.tolist()):
        vals.append(stats.spearmanr(x,yp).statistic)
    vals=np.asarray(vals,float)
    p=np.mean(np.abs(vals)>=abs(obs)-1e-12)
    return obs,p,len(vals)

def partial_r2(y, x_test, x_adjust):
    """Partial R2 for x_test conditional on x_adjust using OLS residual sums of squares."""
    y=np.asarray(y,float)
    xt=np.asarray(x_test,float).reshape(-1,1)
    xa=np.asarray(x_adjust,float).reshape(-1,1)
    one=np.ones((len(y),1))
    Xred=np.c_[one,xa]
    Xfull=np.c_[one,xa,xt]
    bred=np.linalg.lstsq(Xred,y,rcond=None)[0]
    bfull=np.linalg.lstsq(Xfull,y,rcond=None)[0]
    rss_red=np.sum((y-Xred@bred)**2)
    rss_full=np.sum((y-Xfull@bfull)**2)
    return (rss_red-rss_full)/rss_red if rss_red>0 else np.nan

def exact_signflip_p(delta):
    d=np.asarray(delta,float); d=d[np.isfinite(d)]
    obs=abs(np.mean(d)); n=len(d)
    vals=[]
    for signs in itertools.product([-1,1], repeat=n):
        vals.append(abs(np.mean(d*np.asarray(signs))))
    return np.mean(np.asarray(vals)>=obs-1e-12)

def exact_two_group_permutation_p(values, labels, statistic=None):
    """Two-sided exact patient-label permutation. statistic defaults to difference in group means."""
    v=np.asarray(values,float); lab=np.asarray(labels)
    groups=np.unique(lab)
    if len(groups)!=2: raise ValueError('requires exactly two groups')
    if statistic is None:
        statistic=lambda vv,ll: np.mean(vv[ll==groups[0]])-np.mean(vv[ll==groups[1]])
    obs=abs(statistic(v,lab)); n1=np.sum(lab==groups[0]); N=len(v)
    vals=[]
    for idx in itertools.combinations(range(N), n1):
        p=np.full(N,groups[1],dtype=object); p[list(idx)]=groups[0]
        vals.append(abs(statistic(v,p)))
    return np.mean(np.asarray(vals)>=obs-1e-12)
