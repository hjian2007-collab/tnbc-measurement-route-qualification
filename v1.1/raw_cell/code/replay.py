"""Independent direct reconstruction of every integer sum from cell-level draws.
Uses explicit sample ID / bincount, separately implemented pools and RNG calls."""
import numpy as np,json
from pathlib import Path
root=Path(__file__).resolve().parents[1]
D=dict(np.load(root/'data/baseline.npz'));dest=root/'results'
tracks=np.arange(34);np.random.default_rng(20261103).shuffle(tracks)
ct=D['counts'].astype('int64')
ok=(D['source']>=0)&~D['nonmalignant']
total=0;ns=0
for j,(target,where) in enumerate([(0,slice(0,5)),(2,slice(5,8)),(3,slice(8,10))]):
    x=np.column_stack([ct[:,where],ct[:,10:]])
    with np.load(dest/f'primary_pseudobulks_{j}.npz') as f:
        for c,ids in enumerate(np.split(tracks,2)):
            mask=ok&np.isin(D['track'],ids)
            ii=np.where(mask&(D['source']==target))[0]
            bg=np.where(mask&(D['source']!=target))[0]
            y=np.log2(1+1e6*x[ii,:-2]/x[ii,-2,None]);sc=((y-y.mean(axis=0))/y.std(axis=0)).mean(axis=1)
            perm=np.random.default_rng([20261215,j,*sorted(ids.tolist())]).permutation(len(ii))
            priority=np.empty(len(ii),int);priority[perm]=np.arange(len(ii))
            order=np.lexsort((priority,sc))
            k=(3*len(ii)+9)//10
            lo,hi=ii[order[:k]],ii[order[-k:]]
            assert len(np.intersect1d(lo,hi))==0
            for t,truth in enumerate(['abundance','state','mixed']):
                key=f'{truth}_{c+1}_'
                rng=np.random.default_rng([20261103,1,j,t,c])
                a=.28+(t!=1)*.22*rng.uniform(-1,1,4000);h=.5+(t!=0)*.45*rng.uniform(-1,1,4000)
                n=np.clip(rng.binomial(1200,a),1,1199);k=np.round(n*h).astype(int)
                assert np.array_equal(n,f[key+'n_target']) and np.array_equal(k,f[key+'n_high'])
                sums=np.zeros((4000,x.shape[1]),dtype='int64')
                for step,(pool,size) in enumerate([(lo,n-k),(hi,k),(bg,1200-n)]):
                    cells=pool[rng.integers(len(pool),size=size.sum(),dtype='int32')]
                    idx=np.repeat(np.arange(4000),size);total+=size.sum()
                    for gene in range(x.shape[1]):
                        sums[:,gene]+=np.bincount(idx,weights=x[cells,gene],minlength=4000).astype('int64')
                    if step: assert np.array_equal(sums,f[key+('target' if step==1 else 'bulk')])
                ns+=len(n)
info=dict(samples=int(ns),draws=int(total),target_sums_exact=int(ns),bulk_sums_exact=int(ns))
assert ns==72000 and total==ns*1200
(dest/'independent_cell_replay.json').write_text(json.dumps(info,indent=2)+'\n')
print(info)
