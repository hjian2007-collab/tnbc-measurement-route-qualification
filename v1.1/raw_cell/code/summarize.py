"""Derive all figure and spreadsheet inputs from the saved replicate calls."""
import json
from pathlib import Path
import pandas as pd
root=Path(__file__).resolve().parents[1]
p=root/'results'
def load(s):return pd.read_csv(p/(s+'_replicates.csv'),float_precision='round_trip')
def save(df,s):
    df.to_csv(p/(s+'.csv'),index=False)
    return df
m,s,u,r=map(load,['main','stress','source','resplit'])
calls=['Abundance','State','Unresolved']
def counts(d,keys):
    x=d.groupby(keys+['call'],sort=False).size().unstack(fill_value=0).reindex(columns=calls,fill_value=0)
    x.columns=[v+'_call' for v in calls]
    x.insert(0,'n',x.sum(axis=1))
    return x.reset_index()
pr=save(counts(m[m.test=='primary'],['signature','truth']),'primary_known_truth_results')
mix=counts(m[m.test=='mixture'],['signature','level']).rename(columns={'level':'abundance_weight'})
mix.abundance_weight=mix.abundance_weight.astype(float)
save(mix,'mixture_continuum_results')
src=[]
for name,d in u.groupby('signature',sort=False):
    a,b=[d[d.scenario==v] for v in ['normal','conflict']]
    assert (a.replicate.values==b.replicate.values).all()
    src.append([name,a.r.median(),a.passed.mean(),b.alternative.iloc[0],1-b.passed.mean(),b.r.median(),
                len(a),a.passed.sum(),(1-b.passed).sum(),a.r.min(),a.r.max(),b.r.min(),b.r.max()])
src=save(pd.DataFrame(src,columns=['signature','normal_source_r_median','normal_r_ge_0.80_rate',
    'conflict_alternative_source','conflict_r_lt_0.80_rate','conflict_source_r_median','n_pairs','normal_pass','conflict_fail',
    'normal_min','normal_max','conflict_min','conflict_max']),'source_conflict_results')
def stress(keys):
    v=s.assign(correct=s.call==s.truth.str.capitalize(),unresolved=s.call=='Unresolved')
    g=v.groupby(keys,sort=False).agg(n=('call','size'),n_correct=('correct','sum'),n_unresolved=('unresolved','sum')).reset_index()
    g['n_opposite']=g.n-g.n_correct-g.n_unresolved
    for k in ('correct','unresolved','opposite'):g[k+('_error' if k=='opposite' else '')+'_rate']=g['n_'+k]/g.n
    return g[keys+['n','correct_rate','unresolved_rate','opposite_error_rate','n_correct','n_unresolved','n_opposite']].sort_values(keys)
po=save(stress(['test','truth','level']),'stress_pooled')
detail=save(stress(['test','signature','truth','level']),'stress_by_signature')
for key,df in po.groupby('test'):
    save(df,key+'_pooled_summary')
    save(s[s.test==key],key+'_raw')
    save(detail[detail.test==key],key+'_summary_by_signature')
    if key=='cell_number':save(df,'cell_number_robustness')
rs=[]
for i,d in r.groupby('level'):
    pure=d[d.truth!='mixed']
    b=d[d.truth=='mixed']
    rs.append([i+1,len(pure),(pure.call==pure.truth.str.capitalize()).sum(),(pure.call=='Unresolved').sum(),
          (~pure.call.isin(['Unresolved']) & (pure.call!=pure.truth.str.capitalize())).sum(),len(b),(b.call=='Unresolved').sum(),
          (b.call=='State').sum(),(b.call=='Abundance').sum()])
rs=save(pd.DataFrame(rs,columns=['split','pure_n','pure_correct','pure_unresolved','pure_opposite','mixed_n','mixed_unresolved','mixed_state','mixed_abundance']),'resplit_summary')
assert len(pr)==9 and (pr.n==100).all() and len(mix)==15 and (mix.n==25).all()
assert len(po)==34 and po.n.sum()==len(s) and len(rs)==10 and src.n_pairs.sum()==150
tables={k:v.to_numpy().tolist() for k,v in zip(['primary','mixture','source','stress','splits'],[pr,mix,src,po,rs])}
(p/'tables.json').write_text(json.dumps(tables,indent=1)+'\n')
print(pr.to_string(index=False));print(src.to_string(index=False))
