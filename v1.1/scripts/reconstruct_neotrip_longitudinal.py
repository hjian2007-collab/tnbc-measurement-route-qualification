#!/usr/bin/env python3
"""Independent reconstruction from deposited expression and historical Step6 manifest, not recovered historical code."""
import argparse, numpy as np, pandas as pd, statsmodels.api as sm
from scipy.stats import ttest_ind,ttest_1samp,wilcoxon,t
from statsmodels.stats.multitest import multipletests
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--inputs',type=Path,required=True);p.add_argument('--expression-dir',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
f=a.inputs/'GSE319641_Step6_longitudinal_residual_tumor_engagement_v1.0.xlsx';r=pd.read_excel(a.inputs/'TNBC_ImmuneStromal_LockedRegistry_v1.0.xlsx',sheet_name='Registry_v1');genes={x['Signature']:x['Frozen gene membership'].split(',') for _,x in r.iterrows()}
d=pd.read_excel(f,'Primary_Paired_Scores');comp=pd.read_excel(f,'Comparator_Paired_Deltas');ids=d['Baseline Sample_ID'].tolist()+d['D1C2 Sample_ID'].tolist();assert len(set(ids))==300 and len(d)==150 and d.Arm.value_counts().to_dict()=={'CT':79,'CT/A':71};assert d.Patient_ID.equals(comp.Patient_ID)
primary=[c[3:] for c in d if c.startswith('BL_')];other=[c[6:] for c in comp if c.startswith('Delta_')];assert len(primary)==8 and len(other)==15
files=sorted(a.expression_dir.glob('GSE319641_NeoTRIP_baseline_D1C2_TPM_ComBat_all_samples*.gz'));assert len(files)==1
E=pd.read_csv(files[0],sep='\t').set_index('HGNC_approved_symbol').drop(columns=['HGNC_id','entrez_gene_id']);assert E.shape[1]==401
rows=[];compares=[];deltas=[];within=[]
for mode,mat in [('paired300',E[ids]),('all401',E)]:
 Z=mat.sub(mat.mean(axis=1),axis=0).div(mat.std(axis=1,ddof=1),axis=0)
 for s in primary+other:
  g=[x for x in genes[s] if x in Z.index];assert len(g)==len(genes[s]) if len(genes[s])<=3 else len(g)>=max(2,.7*len(genes[s]));v=Z.loc[g].mean();v=(v-v.mean())/v.std(ddof=1);b=v.loc[d['Baseline Sample_ID']].to_numpy();c=v.loc[d['D1C2 Sample_ID']].to_numpy();delta=c-b;xx=delta[d.Arm=='CT/A'];yy=delta[d.Arm=='CT'];w=ttest_ind(xx,yy,equal_var=False);m=sm.OLS(delta,sm.add_constant((d.Arm=='CT/A').astype(int))).fit(cov_type='HC3');fam='MRQ8' if s in primary else 'forced15';rows.append(dict(mode=mode,signature=s,family=fam,nCT=len(yy),nCTA=len(xx),meanCT=yy.mean(),meanCTA=xx.mean(),diff=xx.mean()-yy.mean(),welch_p=w.pvalue,welch_df=w.df,welch_t=w.statistic,HC3_beta=m.params.iloc[1],HC3_se=m.bse.iloc[1],HC3_p=m.pvalues.iloc[1]));
  for arm,z in [('CT',yy),('CT/A',xx)]:within.append(dict(mode=mode,signature=s,family=fam,arm=arm,n=len(z),mean_delta=z.mean(),t_p=ttest_1samp(z,0).pvalue,wilcoxon_p=wilcoxon(z).pvalue))
  if mode=='paired300':
   ref=d if s in primary else comp;diff=np.max(abs(delta-ref['Delta_'+s].to_numpy()));compares.append(dict(signature=s,metric='paired_delta',max_abs_difference=diff));
   if s in primary:compares.extend([dict(signature=s,metric='baseline_score',max_abs_difference=np.max(abs(b-d['BL_'+s]))),dict(signature=s,metric='D1C2_score',max_abs_difference=np.max(abs(c-d['D1C2_'+s])))])
   deltas.extend(dict(patient_id=i,arm=arm,signature=s,baseline=x,D1C2=y,delta=z) for i,arm,x,y,z in zip(d.Patient_ID,d.Arm,b,c,delta))
M=pd.DataFrame(rows);W=pd.DataFrame(within)
for k in ['welch_p','HC3_p']: M[k+'_q']=M.groupby(['mode','family'])[k].transform(lambda x:multipletests(x,method='fdr_bh')[1])
for k in ['t_p','wilcoxon_p']: W[k+'_q']=W.groupby(['mode','family','arm'])[k].transform(lambda x:multipletests(x,method='fdr_bh')[1])
R=pd.read_excel(f,'Primary_Differential_Change',header=2).dropna(subset=['Signature']);R=R[R.Signature.isin(primary)].set_index('Signature');U=M[(M['mode']=='paired300')&(M.family=='MRQ8')].set_index('signature').loc[R.index]
print('Primary paired counts:',d.Arm.value_counts().to_dict());print('Max paired score/delta error:',pd.DataFrame(compares).max_abs_difference.max()); print('Main results:');print(U[['diff','welch_p','welch_p_q','HC3_p','HC3_p_q']].to_string());print('Workbook columns',list(R));
for k,v in [('diff','Δ difference'),('welch_p','Welch P'),('welch_p_q','BH q'),('HC3_p','HC3 P'),('HC3_p_q','HC3 q')]:
 if v in R: compares.append(dict(signature='MRQ8',metric=k,max_abs_difference=np.max(abs(U[k].astype(float)-R[v].astype(float)))))
print('Within-arm hits:',W.query('mode=="paired300" and family=="MRQ8"').groupby('arm').t_p_q.apply(lambda q:(q<.05).sum()).to_dict()); print('All-401 sensitivity MRQ8 FDR hits:',int((M.query('mode=="all401" and family=="MRQ8"').welch_p_q<.05).sum()))
M.to_csv(a.out/'longitudinal_refitted_results.csv',index=False);W.to_csv(a.out/'longitudinal_within_arm.csv',index=False);pd.DataFrame(compares).to_csv(a.out/'longitudinal_comparison.csv',index=False);pd.DataFrame(deltas).to_csv(a.out/'longitudinal_paired_recomputed_scores.csv',index=False)
