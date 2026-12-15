"""Independent source perturbation and information-loss simulations."""
import numpy as np,pandas as pd,time
from generate import (score,tails,rng,draw,prov,track,src,allowed,X,tg,indices,pack,parts,generate,cfg,
                      names,sources,N,M,dest,truths,z)
def profile(v):
    p=np.log2(1+1e6*v[:,:,:-2]/v[:,:,-2,None])
    return (p/np.maximum(p.sum(1,keepdims=True),1e-12)).mean(2)
def conflict():
    # Each source is sampled independently. Preserve the four unmanipulated sources
    # within a paired ordinary/challenge comparison. Rank ties randomly within pool.
    rows=[];diagnostic=[];split=parts('main')
    for j,name in enumerate(names):
        alt=sources.index(cfg['alternative_sources_as_recorded'][j]);target=tg[j]
        r=cfg['source_reps'];n=np.full(r,N)
        cohorts=[]
        for c,ids in enumerate(split):
            mask=allowed&np.isin(track,ids)
            pools=[X[j][mask&(src==s)] for s in range(6)]
            a=np.stack([draw(rng(4,j,c,s),pool,n) for s,pool in enumerate(pools)],axis=1)
            cohorts.append(profile(a))
            if c==1:
                for s in (target,alt):
                    pool=pools[s];y=score(pool,'main',0)
                    lo,hi=tails(y,rng(5,j,s))
                    sel=lo if s==target else hi
                    diagnostic.append(dict(signature=name,source=sources[s],role='target' if s==target else 'alternative',
                         n_pool=len(y),n_selected=len(sel),mean_score=y.mean(),selected_score=y[sel].mean()))
                    a[:,s,:]=draw(rng(6,j,s),pool[sel],n)
                cohorts.append(profile(a))
        x,y,w=cohorts
        for case,other in [('normal',y),('conflict',w)]:
            cor=(z(x,1)*z(other,1)).mean(1)
            assert np.isfinite(cor).all() and np.allclose(other.sum(1),1)
            for t in range(r):
                rows.append(dict(signature=name,scenario=case,replicate=t,alternative=sources[alt],r=cor[t],
                         passed=int(cor[t]>=cfg['portability_gate']),
                         **{f'profile{k+1}_{sn}':v[t,s] for k,v in enumerate((x,other)) for s,sn in enumerate(sources)}))
    pd.DataFrame(rows).to_csv(dest/'source_replicates.csv',index=False)
    pd.DataFrame(diagnostic).to_csv(dest/'source_pools.csv',index=False)
def stress():
    rows=[];checks=[];start=time.time()
    for block,(label,grid) in enumerate([('cell_number','cells_grid'),('donor_number','donors_grid'),
                                         ('annotation_error','error_grid'),('depth_downsampling','depth_grid')]):
        for j,name in enumerate(names):
            split=parts('main')
            full=[indices(j,ids)[0] for ids in split]
            for li,level in enumerate(cfg[grid]):
                n=level if block==0 else N
                e=level if block==2 else 0
                f=level if block==3 else 1
                rep=cfg['cell_number_reps'] if block==0 else cfg['stress_reps']
                if block==1:
                    sub=[]
                    for c,ids in enumerate(split):
                        sub.append([])
                        for i in range(rep):
                            sample=rng(10,li,c,i).choice(ids,level,replace=False)
                            ps,info=indices(j,sample)
                            checks.append(dict(signature=name,cohort=c+1,level=level,replicate=i,
                                               tracks=' '.join(map(str,sample)),**info))
                            sub[-1].append(ps)
                for t,truth in enumerate(truths[:2]):
                    arr=[]
                    for c in range(2):
                        r=rng(8,block,j,li,t,c)
                        if block==1:
                            a=np.vstack([generate(j,sub[c][i],r,1-t,t,1,n,M)[0] for i in range(rep)])
                        else:
                            a=generate(j,full[c],r,1-t,t,rep,n,M,err=e,depth=f)[0]
                        arr.append(a)
                    rows.append(pack(j,truth,label,level,arr))
        print(label,round(time.time()-start,2),'s',flush=True)
    pd.concat(rows,ignore_index=True).to_csv(dest/'stress_replicates.csv',index=False)
    pd.DataFrame(checks).to_csv(dest/'donor_pools.csv',index=False)
if __name__=='__main__':conflict();stress()
