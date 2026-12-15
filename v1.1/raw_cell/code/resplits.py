"""Fixed ancillary analysis: ten additional track splits. No model or threshold changes."""
from generate import (np,pd,prov,indices,pack,generate,cfg,names,N,M,dest,truths,rng)
def split(b):
    r=rng(41,b);i,j=prov['track_pair']
    while True:
        a,c=np.split(r.permutation(prov['n_overlap']),2)
        if (i in a)==(j in a):return a,c
def run():
    rows=[];checks=[]
    for b in range(cfg['extra_splits']):
        ch=split(b)
        for j,name in enumerate(names):
            pp=[]
            for c,ids in enumerate(ch):
                ps,info=indices(j,ids)
                pp.append(ps)
                checks.append(dict(run=b,signature=name,cohort=c+1,tracks=' '.join(map(str,ids)),**info))
            for t,truth in enumerate(truths):
                arr=[generate(j,pp[c],rng(42,b,j,t,c),*cfg['amplitudes'][truth],cfg['primary_reps'],N,M)[0] for c in (0,1)]
                rows.append(pack(j,truth,'resplit',b,arr))
    pd.concat(rows,ignore_index=True).to_csv(dest/'resplit_replicates.csv',index=False)
    pd.DataFrame(checks).to_csv(dest/'resplit_pools.csv',index=False)
if __name__=='__main__':run()
