"""Independent check using nested least-squares models on stored pseudobulk counts."""
import json,hashlib
import pandas as pd,numpy as np
from pathlib import Path
root=Path(__file__).resolve().parents[1];out=root/'results';ref=root/'reference'
cfg=json.loads((root/'design.json').read_text())
def label(d,e):
    if min(d,e)>0 and max(d,e)>=.25:return 'State'
    if max(d,e)<0 and min(d,e)<=-.25:return 'Abundance'
    return 'Unresolved'
def scorer(x):
    z=np.log1p(x[:,:-2]*1e6/x[:,[-2]])/np.log(2)
    return np.mean((z-z.mean(0))/np.where(z.std(0)>1.e-12,z.std(0),1),axis=1)
def regression(a,s,b):
    def rss(*u):
        mat=np.column_stack((np.ones(len(a)),*u))
        res=b-mat@np.linalg.lstsq(mat,b,rcond=None)[0]
        return res@res
    full=rss(a,s)
    return 1-full/rss(s),1-full/rss(a)
def verify():
    df=pd.read_csv(out/'main_replicates.csv')
    assert len(df)==1275
    split=pd.read_csv(out/'main_split.csv');assert len(split)==split.track_index.nunique()==34
    assert split.groupby('partition').size().tolist()==[17,17]
    assert pd.read_csv(out/'main_pools.csv').shared.sum()==0
    n=0;errors=[];se=[];n_calls=0
    for j,name in enumerate(cfg['signature_targets']):
        with np.load(out/f'primary_pseudobulks_{j}.npz') as pack:
            for t in ('abundance','state','mixed'):
                tmp=df[(df.signature==name)&(df.truth==t)].sort_values('replicate')
                assert tmp.replicate.tolist()==list(range(100))
                ds=[]
                for c in ['1','2']:
                    prefix=t+'_'+c+'_'
                    d={k[len(prefix):]:pack[k] for k in pack.files if k.startswith(prefix)}
                    assert (d['bulk']>=d['target']).all() and (d['target']>=0).all()
                    assert np.array_equal(d['n_target'],d['observed']) and (d['n_high']<=d['n_target']).all()
                    if t=='abundance':assert np.max(abs(d['n_high']-.5*d['n_target']))<=.5
                    if t=='state':assert np.allclose(d['a_draw'],.28)
                    assert len(d['n_high'])==4000
                    dc=[]
                    for row in tmp.itertuples():
                        sl=slice(row.replicate*40,(row.replicate+1)*40)
                        a=d['n_target'][sl]/1200
                        b=scorer(d['bulk'][sl]);s=scorer(d['target'][sl])
                        se.extend([abs(s-d['state_score'][sl]).max(),abs(b-d['bulk_score'][sl]).max()])
                        ad,ss=regression(a,s,b);dc.append(ss-ad)
                        errors.extend([ad-getattr(row,'adi'+c),ss-getattr(row,'ssi'+c),ss-ad-getattr(row,'delta'+c)])
                        n+=1
                    ds.append(dc)
                fin=[label(x,y) for x,y in zip(*ds)]
                assert fin==tmp.call.tolist();n_calls+=len(fin)
    assert max(abs(np.array(errors)))<1e-9 and max(se)<1e-9
    src=pd.read_csv(out/'source_replicates.csv');assert len(src)==300
    for _,r in src.iterrows():
        x,y=[r.filter(like='profile'+str(i)+'_').to_numpy(float) for i in (1,2)]
        assert abs(np.corrcoef(x,y)[0,1]-r.r)<1e-10 and int(r.r>=.80)==r.passed
    for filename in ('main_pools','donor_pools','resplit_pools'):
        z=pd.read_csv(out/(filename+'.csv'))
        assert (z.shared==0).all() and (z.high_score>z.low_score).all()
        assert (z.n_high==z.n_low).all() and (z.n_high==(3*z.n_target+9)//10).all()
    assert len(pd.read_csv(out/'stress_replicates.csv'))==4380
    assert len(pd.read_csv(out/'resplit_replicates.csv'))==9000
    info=dict(primary_pseudobulks=n*40,cohort_fits=n,independent_primary_decisions=n_calls,
          max_score_abs_error=max(se),max_adi_ssi_delta_abs_error=float(max(abs(np.array(errors)))),
          source_correlations_rechecked=len(src))
    for file in sorted(out.glob('*_replicates.csv*')):
        if file.name=='source_replicates.csv':continue
        test=pd.read_csv(file)
        assert [label(x,y) for x,y in zip(test.delta1,test.delta2)]==test.call.tolist()
        assert np.isfinite(test[['adi1','adi2','ssi1','ssi2','delta1','delta2']]).all().all()
        info[file.name]=len(test)
    (out/'independent_checks.json').write_text(json.dumps(info,indent=2)+'\n')
    print(json.dumps(info,indent=2))
if __name__=='__main__':verify()
