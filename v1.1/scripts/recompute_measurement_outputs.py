#!/usr/bin/env python3
"""Independent verification from archived numerical intermediate inputs, NOT raw-cell resampling."""
import argparse, itertools, numpy as np, pandas as pd
from pathlib import Path
from scipy.stats import pearsonr,spearmanr,fisher_exact
from statsmodels.stats.multitest import multipletests
p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True);S=a.source;checks=[]
def record(metric,value,reference=None):
 checks.append({'metric':metric,'computed':value,'archived_reference':reference,'absolute_difference':abs(value-reference) if isinstance(reference,(int,float,np.number)) else None});print(metric,value,'reference',reference)
# Fig2 source correlations from the saved 414 numerical source shares and common6 CSI.
f=S/'Source_Data_Fig_2.xlsx';d=pd.read_excel(f,'CSI_ISE_Sensitivity');m=pd.read_excel(f,'Common6_Profiles');ref=pd.read_excel(f,'CSI_CrossCohort');profiles=m.pivot(index=['dataset','signature'],columns='source',values='balanced_share_common6');assert profiles.shape==(69,6)
for i,j,subset in [('GSE246613','GSE176078','all23'),('GSE246613','Bassez','Bassez_external19')]:
 # Dataset names from workbook; preserve exact historical names.
 names=d.dataset.unique(); i=next(x for x in names if i in x); j=next(x for x in names if j in x)
 x=d[d.dataset==i].set_index('signature'); y=d[d.dataset==j].set_index('signature'); ix=x.index.intersection(y.index)
 if subset=='Bassez_external19':ix=[s for s in ix if not s.startswith('Bassez_')]
 r=ref[(ref.metric_space=='common6')&(ref.subset==subset)&(ref.pair==('GSE246613_vs_GSE176078' if subset=='all23' else 'GSE246613_vs_Bassez'))].iloc[0]
 record(f'CSI {subset} Pearson',pearsonr(x.loc[ix,'common6_CSI'],y.loc[ix,'common6_CSI']).statistic,r.pearson_CSI);record(f'CSI {subset} Spearman',spearmanr(x.loc[ix,'common6_CSI'],y.loc[ix,'common6_CSI']).statistic,r.spearman_CSI);record(f'CSI {subset} dominant agreement',int((x.loc[ix,'common6_dominant']==y.loc[ix,'common6_dominant']).sum()),int(r.harmonized_dominant_agreement_n))
# independent full-profile correlation recomputed, rather than relying on table of r.
pr=[]
for i,j in itertools.combinations(profiles.index.get_level_values('dataset').unique(),2):
 x=profiles.loc[i];y=profiles.loc[j];ix=x.index.intersection(y.index);rs=[pearsonr(x.loc[s],y.loc[s]).statistic for s in ix];record(f'{i} vs {j} median profile Pearson',np.median(rs));pr.extend({'dataset_a':i,'dataset_b':j,'signature':s,'r':r} for s,r in zip(ix,rs))
pd.DataFrame(pr).to_csv(a.out/'source_profile_correlations_recomputed.csv',index=False)
# Abundance-state independent transfer and positive control, saved intermediate patient values.
f=S/'Source_Data_Fig_3.xlsx';d=pd.read_excel(f,'CrossCohort_Comparison');d=d[d.validation_role=='independent transfer'];record('Delta transfer n',len(d),9);record('Delta Pearson',pearsonr(d.delta_G246,d.delta_G169).statistic,.8319624238307989);record('Delta Spearman',spearmanr(d.delta_G246,d.delta_G169).statistic,.8833333333333333);record('Delta direction agreement',int((np.sign(d.delta_G246)==np.sign(d.delta_G169)).sum()),6)
def exact_mean(x,y):
 x=np.array(x);y=np.array(y);v=np.r_[x,y];obs=x.mean()-y.mean();vals=[]
 for ix in itertools.combinations(range(len(v)),len(x)):
  mask=np.zeros(len(v),bool);mask[list(ix)]=True;vals.append(v[mask].mean()-v[~mask].mean())
 return np.mean(np.abs(vals)>=abs(obs)-1e-12)
for sheet,col in [('Patient_Abundance','frac_CXCL13_T'),('Patient_State','Bassez_CD8_state')]:
 d=pd.read_excel(f,sheet);x=d.loc[d.efficacy=='PR',col];y=d.loc[d.efficacy=='SD',col];record(f'{sheet} PR mean',x.mean());record(f'{sheet} SD mean',y.mean());record(f'{sheet} exact P',exact_mean(x,y),.0357142857142857 if sheet=='Patient_Abundance' else .875)
# Fig4: recompute BH from archived per-signature P (not AUCs from patients).
f=S/'Source_Data_Fig_4.xlsx';d=pd.read_excel(f,'External19_Family');
for k in ['bulk','abundance','state']:
 q=multipletests(d[f'{k}_p'],method='fdr_bh')[1];record(f'Bassez {k} BH hits',int((q<.05).sum()),6 if k=='state' else 0);record(f'Bassez {k} max q difference',np.max(abs(q-d[f'{k}_q_external19'])),0)
# Fig5: PCA on actual saved sample x signature score matrix, with sign aligned to archived loading.
f=S/'Source_Data_Fig_5.xlsx';d=pd.read_excel(f,'Temporal_Sample_Scores',header=2);cols=[c for c in d if c.endswith('_bulk')];X=d[cols];assert X.shape==(101,23) and X.notna().all().all();X=(X-X.mean())/X.std(ddof=1);u,sv,v=np.linalg.svd(X,full_matrices=False);load=pd.read_excel(f,'PC1_Loadings',header=2).set_index('signature');target=load.loc[[c[:-5] for c in cols],'PC1_loading'].to_numpy();sgn=np.sign(np.dot(v[0],target));pc=sgn*u[:,0]*sv[0];loading=sgn*v[0];record('PC1 explained variance',sv[0]**2/(sv**2).sum(),float(pd.read_excel(f,'PC_Variance',header=2).iloc[0].variance_explained));record('PC1 loading max error',np.max(abs(loading-target)),0);loo=[]
for j in range(len(cols)):
 u1,s1,v1=np.linalg.svd(X.drop(columns=cols[j]),full_matrices=False);loo.append(abs(pearsonr(pc,u1[:,0]*s1[0]).statistic))
record('PC1 leave-one-signature-out min correlation',min(loo));pd.DataFrame({'signature':[c[:-5] for c in cols],'loading':loading,'archive_loading':target,'LOO_r':loo}).to_csv(a.out/'PC1_loadings_recomputed.csv',index=False)
pd.DataFrame({'batch':d.batch,'cohort':d.cohort,'response_group':d.response_group,'treatment':d.treatment,'PC1':pc}).to_csv(a.out/'PC1_scores_recomputed.csv',index=False)
record('Fisher early-clearance selection',fisher_exact([[0,54],[160,11]]).pvalue)
pd.DataFrame(checks).to_csv(a.out/'measurement_recomputation_checks.csv',index=False)
