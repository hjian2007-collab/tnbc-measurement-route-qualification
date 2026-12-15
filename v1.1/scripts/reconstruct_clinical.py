#!/usr/bin/env python3
"""Independent reconstruction, 2026-12-15, NOT an original historical script.
Starts from deposited gene-level expression, archived cohort manifests/scores and frozen registry.
Proxy composites reverse-engineered from outcome-blind archived proxy values, not outcomes.
No parameters selected using pCR or prior clinical significance.
"""
import argparse, pathlib, numpy as np, pandas as pd, statsmodels.api as sm, warnings
from statsmodels.stats.multitest import multipletests
from scipy.stats import norm
from scipy.stats import fisher_exact
from pathlib import Path
P=argparse.ArgumentParser(); P.add_argument('--inputs',type=Path,required=True); P.add_argument('--expression-dir',type=Path,required=True); P.add_argument('--archive',type=Path,required=True); P.add_argument('--out',type=Path,required=True);args=P.parse_args(); I=args.inputs; EDIR=args.expression_dir; A=args.archive/'data/processed'; O=args.out;O.mkdir(parents=True,exist_ok=True)
reg=pd.read_excel(I/'TNBC_ImmuneStromal_LockedRegistry_v1.0.xlsx',sheet_name='Registry_v1'); genes={r['Signature']:r['Frozen gene membership'].split(',') for _,r in reg.iterrows()}; assert len(genes)==23
markers=pd.read_csv(I/'geneSets_Supplementary_Table1(1).txt',sep='\t'); markers={r.GeneSet:r.Genes.split(';') for _,r in markers[markers.GeneSet.str.startswith('cTME_')].iterrows()}
neo=pd.read_excel(I/'GSE319641_primary8_interaction_analysis_v1.0.xlsx',sheet_name='Baseline_Scores').dropna(subset=['Sample_ID']); neo2=pd.read_excel(I/'GSE319641_Step5_naive_bulk_comparator_stress_test_v1.0.xlsx',sheet_name='Baseline_Comparator_Scores').dropna(subset=['Sample_ID']); neo=neo.merge(neo2,on=['Sample_ID','Patient_ID','Arm','pCR','pCR.num','Batch'],validate='one_to_one'); neo['t']=(neo.Arm=='CT/A').astype(int);neo['y']=neo['pCR.num']; assert len(neo)==241 and neo.t.sum()==119
ispy=pd.read_excel(I/'GSE194040_TNBC_formal_qualification_analysis_v1.0.xlsx',sheet_name='Signature_Scores');ispy['Patient_ID']=ispy.Patient_ID.astype(str);ispy['t']=ispy.Treatment_binary;ispy['y']=ispy.pCR;ispy['proc']=(ispy.Processing=='ComBat Adjust').astype(int);assert len(ispy)==114 and ispy.t.sum()==29

def z(x,ddof=1): return (x-x.mean())/x.std(ddof=ddof)
def fit(d,s,adj=None,inter=False,covs=()):
 x=pd.DataFrame({'s':d[s],'t':d.t},index=d.index)
 for c in covs:x[c]=d[c]
 if adj:x['a']=d[adj]
 if inter:x['st']=d[s]*d.t
 X=sm.add_constant(x); assert np.linalg.matrix_rank(X)==X.shape[1], (s,adj,inter,'singular')
 with warnings.catch_warnings(record=True) as w:
  warnings.simplefilter('always'); res=sm.GLM(d.y,X,family=sm.families.Binomial()).fit(maxiter=200, tol=1e-10)
 term='st' if inter else 's'; return dict(beta=res.params[term],se=res.bse[term],p=res.pvalues[term],OR=np.exp(res.params[term]),converged=bool(res.converged),warnings='; '.join(str(a.message) for a in w))

def compare(name,new,ref,cols):
 for k,v in cols.items():
  a=new[k].to_numpy(float); b=ref[v].to_numpy(float); dif=np.max(np.abs(a-b)); comparisons.append(dict(dataset=name,metric=k,reference_column=v,n=len(a),max_abs_diff=dif,pass_tolerance=bool(np.allclose(a,b,atol=1e-6,rtol=1e-5))))

comparisons=[]; scores_audit=[]; summary=[]; model_rows=[]; coverage=[]
for name,d,id,cov,pat in [('neotrip',neo,'Sample_ID',(),'GSE319641_NeoTRIP_baseline_D1C2_TPM_ComBat_all_samples*.gz'),('ispy2',ispy,'Patient_ID',('MP','proc'),'GSE194040_ISPY2ResID_AgilentGeneExp*.gz')]:
 files=sorted(EDIR.glob(pat)); assert len(files)==1,(pat,files);f=files[0]; ids=d[id].astype(str).tolist()
 if name=='neotrip': E=pd.read_csv(f,sep='\t',usecols=['HGNC_approved_symbol']+ids).set_index('HGNC_approved_symbol')[ids]
 else: E=pd.read_csv(f,sep='\t',index_col=0)[ids]
 assert E.index.is_unique
 Z=E.sub(E.mean(axis=1),axis=0).div(E.std(axis=1,ddof=1),axis=0)
 proxy=pd.read_csv(A/name/('baseline_composition_proxy_scores.csv' if name=='neotrip' else 'cTME_composition_proxy_scores_n114.csv'));proxy[id]=proxy[id].astype(str);proxy=proxy.set_index(id).loc[ids]
 new=d.copy()
 for s,g in genes.items():
  found=[k for k in g if k in Z.index]; assert len(found)==len(g) if len(g)<=3 else len(found)>=max(2,.7*len(g))
  sc=z(Z.loc[found].mean(axis=0),1).to_numpy(); assert np.isfinite(sc).all(); diff=np.max(abs(sc-d[s].to_numpy())); scores_audit.append([name,'signature',s,len(g),len(found),diff]);new[s]=sc
 for s,g in markers.items():
  found=[k for k in g if k in Z.index]; sc=z(Z.loc[found].mean(axis=0),0).to_numpy(); assert np.isfinite(sc).all();new[s]=sc;scores_audit.append([name,'proxy',s,len(g),len(found),np.max(abs(sc-proxy[s].to_numpy()))])
 # Reconstructed from archived scores: fixed nested equal-weight means, re-standardized using ddof=0.
 for s,cs in {'Tcell_comp':['cTME_T_cells_CD4','cTME_T_cells_CD8'],'Myeloid_comp':['cTME_Dendritic_cells','cTME_Macrophages','cTME_Monocytes'],'TB_comp':['Tcell_comp','cTME_B_cells'],'BMyeloid_comp':['Myeloid_comp','cTME_B_cells'],'Immune4_comp':['Tcell_comp','Myeloid_comp','cTME_B_cells','cTME_Mast_cells']}.items():
  new[s]=z(new[cs].mean(axis=1),0);scores_audit.append([name,'composite',s,len(cs),len(cs),np.max(abs(new[s].to_numpy()-proxy[s].to_numpy()))])
 refadj=pd.read_csv(A/name/('composition_adjusted_generic_BH23.csv' if name=='neotrip' else 'composition_adjusted_primary_n114_all23.csv')).set_index('Signature'); assert set(refadj.index)==set(genes)
 routes=refadj.Route.to_dict(); compatible=[s for s in genes if routes[s] in ('ecosystem','bulk')];assert len(compatible)==8
 for scope,sub in [('primary',new)]+([('GPL20078',new[new.Platform=='GPL20078'])] if name=='ispy2' else []):
  for workflow in (['naive','adjusted'] if scope=='primary' else ['adjusted']):
   for inter in [False,True]:
    rs=[]
    for s in genes:
     
     try: row=fit(sub,s,refadj.loc[s,'Composition_proxy'] if workflow=='adjusted' else None,inter,cov)
     except Exception as e: row=dict(beta=np.nan,se=np.nan,p=np.nan,OR=np.nan,converged=False,warnings=type(e).__name__+': '+str(e));print('FIT FAILED',name,scope,workflow,inter,s,str(e),flush=True)
     row.update(Signature=s,Route=routes[s],dataset=name,scope=scope,workflow=workflow,model='interaction' if inter else 'generic',N=len(sub));rs.append(row)
    out=pd.DataFrame(rs).set_index('Signature');out['q23']=multipletests(out.p.fillna(1),method='fdr_bh')[1];out['q8']=np.nan;out.loc[compatible,'q8']=multipletests(out.loc[compatible,'p'].fillna(1),method='fdr_bh')[1];out['q15']=np.nan;other=[s for s in genes if s not in compatible];out.loc[other,'q15']=multipletests(out.loc[other,'p'].fillna(1),method='fdr_bh')[1]
    for family,c in [('all23','q23'),('MRQ8','q8'),('forced15','q15')]:
     summary.append(dict(dataset=name,scope=scope,workflow=workflow,model='interaction' if inter else 'generic',family=family,N=len(sub),tested=out[c].notna().sum(),q05=(out[c]<.05).sum(),q10=(out[c]<.10).sum()))
    model_rows.append(out.reset_index());label=f'{name}_{scope}_{workflow}_{"interaction" if inter else "generic"}'
    if name=='neotrip' and scope=='primary':
     if workflow=='naive' and not inter: ref=pd.read_csv(A/name/'naive_bulk_generic_BH23.csv').set_index('Signature');compare(label,out.loc[ref.index],ref,{'beta':'Beta','OR':'OR','p':'P','q23':'BH_q23'})
     elif workflow=='naive' and inter:
      x=pd.read_excel(A/'semi_synthetic/Phase3_conventional_vs_measurement_aware_benchmark.xlsx',sheet_name='NeoTRIP_23').dropna(subset=['Signature']).set_index('Signature');compare(label,out.loc[x.index],x,{'OR':'Interaction_OR','p':'Interaction_P','q23':'Interaction_q_conventional23'})
     elif workflow=='adjusted':
      ref=pd.read_csv(A/name/('composition_adjusted_interaction_BH23.csv' if inter else 'composition_adjusted_generic_BH23.csv')).set_index('Signature');compare(label,out.loc[ref.index],ref,{'beta':'Interaction_beta' if inter else 'Beta','OR':'Interaction_OR' if inter else 'OR','p':'P','q23':'BH_q23'})
    elif name=='ispy2' and workflow=='adjusted':
     ref=pd.read_csv(A/name/('composition_adjusted_primary_n114_all23.csv' if scope=='primary' else 'composition_adjusted_GPL20078_n85_all23.csv')).set_index('Signature');pre='Interaction' if inter else 'Generic';compare(label,out.loc[ref.index],ref,{'beta':pre+'_beta','OR':pre+'_OR','p':pre+'_P','q23':pre+'_BH23_q'})
    elif name=='ispy2' and workflow=='naive' and scope=='primary':
     ref=pd.read_csv(A/name/'three_workflow_signature_comparison_n114.csv').dropna(subset=['Signature']).set_index('Signature');ref=ref.loc[ref.index.intersection(out.index)];compare(label,out.loc[ref.index],ref,{'OR':'Interaction OR/SD' if inter else 'Generic OR/SD','p':'Wald P' if inter else 'Generic P','q23':'Wald q' if inter else 'Generic q'})
    # check route-matched adjusted and unadjusted reference separately
    if name=='ispy2' and (workflow=='adjusted' or scope=='primary'):
     filename=('composition_adjusted_primary_n114_MRQ8.csv' if scope=='primary' else 'composition_adjusted_GPL20078_n85_MRQ8.csv') if workflow=='adjusted' else 'MRQ_unadjusted_primary_n114_MRQ8.csv'; ref=pd.read_csv(A/name/filename).set_index('Signature'); compare(label+'_MRQ8',out.loc[ref.index],ref,{'q8':'Interaction_BH8_q' if inter else 'Generic_BH8_q'})
 pd.DataFrame({'n':[len(d)],'treatment':[int(d.t.sum())],'pCR':[int(d.y.sum())],'genes':[len(E)]}).to_csv(O/f'{name}_cohort_QC.csv',index=False)
S=pd.DataFrame(scores_audit,columns=['dataset','type','name','frozen_n','available_n','max_abs_diff']);S.to_csv(O/'score_comparison.csv',index=False);C=pd.DataFrame(comparisons);C.to_csv(O/'clinical_numeric_comparison.csv',index=False);pd.DataFrame(summary).to_csv(O/'clinical_workflow_counts.csv',index=False);M=pd.concat(model_rows,ignore_index=True);M.to_csv(O/'clinical_refitted_models.csv',index=False)
print(S.groupby(['dataset','type']).max_abs_diff.agg(['count','max']).to_string());print('numeric tests',len(C),'passed',C.pass_tolerance.sum());print(C[~C.pass_tolerance].to_string(index=False));print('models',len(M),'converged',M.converged.sum()); print(M[~M.converged][['dataset','scope','workflow','model','Signature','warnings']].to_string(index=False));print(pd.DataFrame(summary).query('family=="all23" or family=="MRQ8"').to_string(index=False));print(M.query('dataset=="ispy2" and Signature=="Hammerl_Excluded8" and model=="interaction"')[['scope','workflow','OR','p','q8']].to_string(index=False))
