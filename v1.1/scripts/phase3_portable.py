import numpy as np, math, csv, os
from scipy.special import expit
from scipy.stats import norm
SEED=2026110304; N=241; NREP=300; BETA=math.log(1.75)
p0=58/122; p1=63/119; ALPHA=math.log(p0/(1-p0)); GAMMA=math.log((p1/(1-p1))/(p0/(1-p0)))
CORRS=np.array([0.9045422060635142,0.911505032879101,0.6860211907879104,0.6772943439669633,0.26060988335952906,0.6686736493156523,0.6867854975069088,0.1336190540900634,0.43462519473236283,0.6844637481667986,0.7467427023777162,0.687261453749024,0.6529553337702411,0.13393639414081096,0.8960074347112721])
NAMES=['IFNG4','Bassez_CD8_Expansion5','Bassez_CD4_Th1_Tfh3','Bassez_PreEffectorMemory2','Bassez_InhibitoryMac2','Zhang_SPP1_TREM2_NR4','Zhang_CXCL9_MMP9_R3','Zhang_FCN1_Monocyte3','cDC1_Breast_Operational2','TLS_ST30','Zhang_SuppressiveMyeloid3','Croizer_ECMmyCAF2','Croizer_TGFbmyCAF2','Croizer_Detox_iCAF2','Tumor_MHCII_Operational4']
rng=np.random.default_rng(SEED)

def bh(p):
    p=np.asarray(p,float); m=len(p); order=np.argsort(p); q=np.empty(m); cur=1.0
    for ii in range(m-1,-1,-1):
        idx=order[ii]; rank=ii+1; cur=min(cur,p[idx]*m/rank); q[idx]=cur
    return np.minimum(q,1)

def fit_logit(X,y,maxit=25):
    b=np.zeros(X.shape[1])
    for _ in range(maxit):
        mu=expit(np.clip(X@b,-30,30)); w=np.maximum(mu*(1-mu),1e-8)
        H=X.T@(w[:,None]*X); g=X.T@(y-mu)
        try: step=np.linalg.solve(H+1e-9*np.eye(H.shape[0]),g)
        except np.linalg.LinAlgError: return None
        b=b+step
        if np.max(np.abs(step))<1e-8: break
    mu=expit(np.clip(X@b,-30,30)); w=np.maximum(mu*(1-mu),1e-8); H=X.T@(w[:,None]*X)
    try: cov=np.linalg.inv(H+1e-9*np.eye(H.shape[0]))
    except np.linalg.LinAlgError: return None
    se=np.sqrt(np.diag(cov)); p=2*norm.sf(np.abs(b/se)); return b,p

def zstd(x): return (x-x.mean())/x.std(ddof=1)
def make_T():
    t=np.array([0]*122+[1]*119,float); rng.shuffle(t); return t

def make_panel():
    S=zstd(rng.normal(size=N))
    valid_null=np.column_stack([zstd(rng.normal(size=N)) for _ in range(7)])
    proxies=[]
    for r in CORRS:
        proxies.append(zstd(r*S+math.sqrt(max(1-r*r,0))*rng.normal(size=N)))
    return S,valid_null,np.column_stack(proxies)

def fit_generic(score,T,y):
    f=fit_logit(np.column_stack([np.ones(N),score,T]),y); return (np.nan,1.0) if f is None else (f[0][1],f[1][1])
def fit_inter(score,T,y):
    f=fit_logit(np.column_stack([np.ones(N),score,T,score*T]),y); return (np.nan,1.0) if f is None else (f[0][3],f[1][3])

import argparse
parser = argparse.ArgumentParser()
parser.add_argument('--out', required=True)
args = parser.parse_args()
os.makedirs(args.out, exist_ok=True)
# generic effect scenario and pure null
metrics=[]; proxy_stats={name:[] for name in NAMES}
for effect_label,beta in [('effect',BETA),('null',0.0)]:
    aware_match=[]; conv_match=[]; any_mismatch=[]; mismatch_count=[]; mismatch_fraction=[]; top_mismatch=[]; valid_null_count=[]
    for rep in range(NREP):
        T=make_T(); S,V,P=make_panel(); y=rng.binomial(1,expit(ALPHA+GAMMA*T+beta*S))
        scores=[S]+[V[:,j] for j in range(7)]+[P[:,j] for j in range(15)]
        fits=[fit_generic(sc,T,y) for sc in scores]
        betas=np.array([x[0] for x in fits]); pvals=np.array([x[1] for x in fits])
        q8=bh(pvals[:8]); q23=bh(pvals)
        aware_match.append(q8[0]<0.05); conv_match.append(q23[0]<0.05)
        any_mismatch.append(np.any(q23[8:]<0.05)); mismatch_count.append(np.sum(q23[8:]<0.05)); valid_null_count.append(np.sum(q23[1:8]<0.05))
        total=np.sum(q23<0.05); mismatch_fraction.append(np.sum(q23[8:]<0.05)/total if total else 0.0)
        top_mismatch.append(np.argmin(pvals)>=8)
        if effect_label=='effect':
            for j,name in enumerate(NAMES): proxy_stats[name].append((pvals[8+j],q23[8+j],betas[8+j]))
    prefix='generic_'+effect_label
    metrics += [[prefix+'_aware_matched_BH8',np.mean(aware_match)],[prefix+'_conventional_matched_BH23',np.mean(conv_match)],[prefix+'_any_mismatch_BH23',np.mean(any_mismatch)],[prefix+'_mean_mismatch_hits',np.mean(mismatch_count)],[prefix+'_mean_valid_null_hits',np.mean(valid_null_count)],[prefix+'_mismatch_fraction_selected',np.mean(mismatch_fraction)],[prefix+'_top_rank_mismatch',np.mean(top_mismatch)]]

# per proxy generic
proxy_rows=[]
for name,r in zip(NAMES,CORRS):
    arr=proxy_stats[name]; proxy_rows.append([name,r,np.mean([x[0]<0.05 for x in arr]),np.mean([x[1]<0.05 for x in arr]),np.mean([x[2] for x in arr]),np.mean([x[2] for x in arr])/BETA])

# interaction scenarios
int_rows=[]
for OR in [1.0,1.5,2.0]:
    delta=math.log(OR); aware_match=[]; conv_match=[]; any_mis=[]; mis_count=[]; valid_null=[]
    matched_nom=[]; matched_b=[]; proxy_acc={name:[] for name in NAMES}
    for rep in range(NREP):
        T=make_T(); S,V,P=make_panel(); y=rng.binomial(1,expit(ALPHA+GAMMA*T+BETA*S+delta*S*T))
        scores=[S]+[V[:,j] for j in range(7)]+[P[:,j] for j in range(15)]
        fits=[fit_inter(sc,T,y) for sc in scores]; betas=np.array([x[0] for x in fits]); pvals=np.array([x[1] for x in fits])
        q8=bh(pvals[:8]); q23=bh(pvals)
        aware_match.append(q8[0]<0.05); conv_match.append(q23[0]<0.05); matched_nom.append(pvals[0]<0.05); matched_b.append(betas[0])
        any_mis.append(np.any(q23[8:]<0.05)); mis_count.append(np.sum(q23[8:]<0.05)); valid_null.append(np.sum(q23[1:8]<0.05))
        for j,name in enumerate(NAMES): proxy_acc[name].append((pvals[8+j],q23[8+j],betas[8+j]))
    metrics += [[f'interaction_OR{OR}_matched_nominal',np.mean(matched_nom)],[f'interaction_OR{OR}_aware_matched_BH8',np.mean(aware_match)],[f'interaction_OR{OR}_conventional_matched_BH23',np.mean(conv_match)],[f'interaction_OR{OR}_any_mismatch_BH23',np.mean(any_mis)],[f'interaction_OR{OR}_mean_mismatch_hits',np.mean(mis_count)],[f'interaction_OR{OR}_mean_valid_null_hits',np.mean(valid_null)],[f'interaction_OR{OR}_matched_mean_logOR',np.mean(matched_b)]]
    for name,r in zip(NAMES,CORRS):
        arr=proxy_acc[name]
        int_rows.append([OR,name,r,np.mean([x[0]<0.05 for x in arr]),np.mean([x[1]<0.05 for x in arr]),np.mean([x[2] for x in arr]),np.mean([x[2] for x in arr])/(delta if delta else 1.0) if delta else np.nan])

with open(os.path.join(args.out, 'Phase3_summary_v2.csv'),'w',newline='',encoding='utf-8') as f:
    w=csv.writer(f); w.writerow(['metric','value']); w.writerows([['n',N],['replicates',NREP],['true_generic_OR',math.exp(BETA)],['treatment_crude_OR',math.exp(GAMMA)]]+metrics)
with open(os.path.join(args.out, 'Phase3_generic_proxy_performance_v2.csv'),'w',newline='',encoding='utf-8') as f:
    w=csv.writer(f); w.writerow(['proxy','empirical_corr','nominal_selection','BH23_selection','mean_logOR','beta_over_true']); w.writerows(proxy_rows)
with open(os.path.join(args.out, 'Phase3_interaction_proxy_performance_v2.csv'),'w',newline='',encoding='utf-8') as f:
    w=csv.writer(f); w.writerow(['true_interaction_OR','proxy','empirical_corr','nominal_detection','BH23_detection','mean_interaction_logOR','beta_over_true_delta']); w.writerows(int_rows)
for row in metrics: print(row)
