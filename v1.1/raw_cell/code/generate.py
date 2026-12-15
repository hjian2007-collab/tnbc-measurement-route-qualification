"""MRQ-F3-2. Single-cell simulation. No historical outcomes are read."""
import hashlib, json, sys, time
from pathlib import Path
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parents[1]
cfg=json.loads((root/'design.json').read_text())
prov=json.loads((root/'data/provenance.json').read_text())
dest=root/'results';dest.mkdir(exist_ok=True)
raw=dict(np.load(root/'data/baseline.npz'))
for k,v in raw.items():
    assert hashlib.sha256(v.tobytes()).hexdigest()==prov['array_sha256'][k]
src,track=raw['source'],raw['track']
allowed=(src>=0)&(~raw['nonmalignant'])
names=list(cfg['signature_targets'])
sources=prov['sources']
tg=[sources.index(cfg['signature_targets'][name]) for name in names]
genes=[prov['genes'][name] for name in names]
bounds=np.cumsum([0]+list(map(len,genes)))
assert bounds[-1]==raw['counts'].shape[1]-2
X=[np.ascontiguousarray(raw['counts'][:,list(range(bounds[j],bounds[j+1]))+[10,11]]) for j in range(3)]
R=cfg['primary_reps'];N=cfg['n_cells'];M=cfg['n_samples_per_cohort']
def rng(*key,offset=0):return np.random.default_rng([cfg['simulation_seed']+offset,*key])
def parts(mode):
    assert mode=='main'
    v=np.random.default_rng(cfg['split_seed']).permutation(prov['n_overlap'])
    a,b=np.split(v,2)
    assert len(a)==len(b)==cfg['tracks_per_cohort']
    i,j=prov['track_pair'];assert (i in a)==(j in a)
    return a,b
def z(x,axis):
    sd=x.std(axis=axis,keepdims=True)
    return (x-x.mean(axis=axis,keepdims=True))/np.where(sd>1e-12,sd,1.)
def score(x,mode,axis):
    # x = counts for signature genes, total transcriptome UMIs, 174-gene sum
    y=np.log2(1+1.e6*x[...,:-2]/np.maximum(x[...,-2,None],1))
    return z(y,axis).mean(axis=-1)
def tails(y,r):
    n=len(y);k=int(np.ceil(cfg['quantiles'][0]*n))
    if k<1 or 2*k>n or not np.isfinite(y).all():
        raise ValueError("Insufficient or non-finite scores")
    ix=r.permutation(n)
    order=ix[np.argsort(y[ix],kind='stable')]
    lo,hi=order[:k],order[-k:]
    if np.intersect1d(lo,hi).size or not y[lo].mean()<y[hi].mean():
        raise ValueError("No distinct low/high state pools")
    return lo,hi
def indices(j,ids,mode='main'):
    base=np.isin(track,ids)&allowed
    tar=np.flatnonzero(base&(src==tg[j]));other=np.flatnonzero(base&(src!=tg[j]))
    y=score(X[j][tar],mode,0)
    q0,q1=np.quantile(y,cfg['quantiles'])
    lo,hi=tails(y,np.random.default_rng([cfg['tie_seed'],j,*sorted(map(int,ids))]))
    return (tar[lo],tar[hi],other),dict(n_target=len(tar),n_other=len(other),q30=q0,q70=q1,
          n_low=len(lo),n_high=len(hi),shared=len(np.intersect1d(lo,hi)),
          low_score=y[lo].mean(),high_score=y[hi].mean(),coincident_quantiles=int(q0==q1),
          zero_fraction=float((X[j][tar,:-2].sum(1)==0).mean()))
def draw(r,pool,n):
    # Ragged independent replacement sampling; each row owns exactly n[i] draws.
    idx=r.integers(0,len(pool),size=int(n.sum()),dtype=np.int32)
    starts=np.r_[0,np.cumsum(n)[:-1]]
    out=np.zeros((len(n),pool.shape[1]),np.int64); mask=n>0
    if mask.any():out[mask]=np.add.reduceat(pool[idx],starts[mask],axis=0,dtype=np.int64)
    return out
def thin(x,f,r):
    # Thin disjoint categories, preserving the nesting signature <= panel <= transcriptome.
    u=x[:,:-2]
    v=r.binomial(u,f)
    panel=v.sum(1)+r.binomial(x[:,-1]-u.sum(1),f)
    allgenes=panel+r.binomial(x[:,-2]-x[:,-1],f)
    return np.column_stack((v,allgenes,panel))
def classify(d1,d2):
    t=cfg['dominance']
    return np.where((d1>0)&(d2>0)&(np.maximum(d1,d2)>=t),'State',
                    np.where((d1<0)&(d2<0)&(np.minimum(d1,d2)<=-t),'Abundance','Unresolved'))
def fit(a,s,b):
    # Correlations squared after residualizing each predictor and response on the other.
    # An unvarying predictor has zero incremental contribution.
    a,s,b=[z(u,1) for u in (a,s,b)]
    p=(a*b).mean(1);q=(s*b).mean(1);v=(a*s).mean(1)
    def partial(p,q):
        den=(1-q*q)*(1-v*v)
        return np.clip(np.divide((p-v*q)**2,den,out=np.zeros_like(den),where=den>1.e-12),0,1)
    adi,ssi=partial(p,q),partial(q,p)
    return np.stack([adi,ssi,ssi-adi,v],axis=1)
def generate(j,pools,r,na,ns,rep,n,m,mode='main',err=0.,depth=1.):
    """Generate rep*m samples and calculate both lineage and all-cell scores."""
    u=rep*m
    aw=cfg['abundance_halfwidth']
    sw=cfg['state_halfwidth']
    a=cfg['abundance_center']+na*aw*r.uniform(-1,1,u)
    h=cfg['state_center']+ns*sw*r.uniform(-1,1,u)
    nt=r.binomial(n,a)
    nt=np.clip(nt,1,n-1)
    nh=np.rint(nt*h).astype(int)
    ng=[nt-nh,nh,n-nt]
    tar=np.zeros((u,X[j].shape[1]),np.int64);bg=np.zeros_like(tar)
    obs=nt.copy()
    for k,(ii,ngroup) in enumerate(zip(pools,ng)):
        pool=X[j][ii]
        if err:
            flipped=r.binomial(ngroup,err);obs+=flipped if k==2 else -flipped
            correct=draw(r,pool,ngroup-flipped);wrong=draw(r,pool,flipped)
            tar+=correct if k!=2 else wrong
            bg+=wrong if k!=2 else correct
        else:
            if k!=2:tar+=draw(r,pool,ngroup)
            else:bg+=draw(r,pool,ngroup)
    if depth<1: tar=thin(tar,depth,r);bg=thin(bg,depth,r)
    bulk=tar+bg
    state=score(tar.reshape(rep,m,-1),mode,1)
    whole=score(bulk.reshape(rep,m,-1),mode,1)
    abund=(obs/n).reshape(rep,m)
    assert (obs>0).all() and (obs<n).all() and np.isfinite(state).all()
    metrics=fit(abund,state,whole)
    return metrics,dict(target=tar,bulk=bulk,n_target=nt,n_high=nh,observed=obs,bulk_score=whole.ravel(),
                        state_score=state.ravel(),a_draw=a,h_draw=h)
def pack(j,truth,test,level,arr):
    both=np.column_stack(arr)
    d=pd.DataFrame(both,columns=[k+str(i) for i in (1,2) for k in ('adi','ssi','delta','corrAS')])
    d.insert(0,'replicate',np.arange(len(d)))
    d['call']=classify(d.delta1,d.delta2)
    d['truth']=truth;d['signature']=names[j];d['test']=test;d['level']=level
    return d[['test','level','signature','truth','replicate','call']+list(d.columns[1:9])]
truths=['abundance','state','mixed']
def blocks(modes):
    summary=[];qc=[];splits=[]
    for mode in modes:
        t0=time.time();ch=parts(mode)
        for c,ids in enumerate(ch):
            for i in ids:
                splits.append([mode,c+1,i,int((allowed&(track==i)).sum())])
        for j,name in enumerate(names):
            out={};ps=[]
            for c,ids in enumerate(ch):
                pool,info=indices(j,ids,mode);ps.append(pool)
                qc.append(dict(mode=mode,signature=name,cohort=c+1,**info))
            for t,truth in enumerate(truths):
                w1,w2=cfg['amplitudes'][truth]
                res=[]
                for c in range(2):
                    r=rng(1,j,t,c)
                    metrics,pb=generate(j,ps[c],r,w1,w2,R,N,M,mode)
                    res.append(metrics)
                    if mode=='main':
                        for k,v in pb.items():out[f'{truth}_{c+1}_{k}']=v
                summary.append(pack(j,truth,'primary' if mode=='main' else 'sensitivity',mode,res))
            if mode=='main':
                np.savez_compressed(dest/f'primary_pseudobulks_{j}.npz',**out)
                for idx,w in enumerate(cfg['grid']):
                    res=[generate(j,ps[c],rng(2,j,idx,c),w,1-w,cfg['mixture_reps'],N,M)[0] for c in range(2)]
                    summary.append(pack(j,'continuum','mixture',w,res))
        print(mode,round(time.time()-t0,2),'s',flush=True)
    tag='main' if 'main' in modes else 'sensitivity'
    pd.concat(summary,ignore_index=True).to_csv(dest/f'{tag}_replicates.csv',index=False)
    pd.DataFrame(qc).to_csv(dest/f'{tag}_pools.csv',index=False)
    pd.DataFrame(splits,columns=['mode','partition','track_index','cells']).to_csv(dest/f'{tag}_split.csv',index=False)
if __name__=='__main__': blocks(['main'])
