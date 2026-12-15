import sys,json,math,os
from collections import defaultdict
import numpy as np
import pandas as pd
from scipy import stats
sys.path.insert(0,'/mnt/data/heldout_parts')
from parse_rds import Parser,Obj,Proxy,pairlist_dict,strvec

RAW='/mnt/data/heldout_parts/SeuratObject_TNBC.raw'
REG='/mnt/data/heldout_parts/registry23.json'
OUT='/mnt/data/heldout_parts/heldout_results'
os.makedirs(OUT,exist_ok=True)

# helpers
def slots(o): return pairlist_dict(o.attrs)[0] if isinstance(o,Obj) and o.attrs else {}
def first(o,k): return slots(o)[k][0]
def vec_names(o):
    s=slots(o); return strvec(s['names'][0]) if 'names' in s else None

def factor_decode(o):
    s=slots(o); lev=strvec(s['levels'][0]) if 'levels' in s else None
    if lev is None: return o.value
    return [lev[c-1] if isinstance(c,int) and c>0 else None for c in o.value]

def zscore_cols(x):
    # x shape samples x genes, column-wise z across samples
    x=np.asarray(x,float)
    mu=np.nanmean(x,axis=0); sd=np.nanstd(x,axis=0,ddof=1)
    sd=np.where(sd>0,sd,np.nan)
    z=(x-mu)/sd
    return z

def partial_r2(y, x_test, x_adjust):
    y=np.asarray(y,float); xt=np.asarray(x_test,float); xa=np.asarray(x_adjust,float)
    m=np.isfinite(y)&np.isfinite(xt)&np.isfinite(xa)
    y=y[m]; xt=xt[m]; xa=xa[m]
    if len(y)<4: return np.nan
    Xr=np.column_stack([np.ones(len(y)),xa]); Xf=np.column_stack([np.ones(len(y)),xa,xt])
    br=np.linalg.lstsq(Xr,y,rcond=None)[0]; bf=np.linalg.lstsq(Xf,y,rcond=None)[0]
    rr=y-Xr@br; rf=y-Xf@bf
    rssr=float(rr@rr); rssf=float(rf@rf)
    return (rssr-rssf)/rssr if rssr>0 else np.nan

# parse object metadata / sparse matrix pointers
p=Parser(RAW); root=p.read(); rd=slots(root)
ass=rd['assays'][0]; an=vec_names(ass); RNA=ass.value[an.index('RNA')]
counts=first(RNA,'counts'); cs=slots(counts)
dims=cs['Dim'][0].value; n_genes,n_cells=map(int,dims)
dn=cs['Dimnames'][0].value; genes=strvec(dn[0]); cells=strvec(dn[1])
gene_to_idx={g:i for i,g in enumerate(genes)}
i_proxy=cs['i'][0].value; x_proxy=cs['x'][0].value; p_arr=np.array(cs['p'][0].value,dtype=np.int64)
assert isinstance(i_proxy,Proxy) and isinstance(x_proxy,Proxy)

md=rd['meta.data'][0]; mn=vec_names(md); cols=dict(zip(mn,md.value))
row_names=strvec(slots(md)['row.names'][0]); assert row_names==cells
groups=np.array(strvec(cols['group']),dtype=object)
clusters=np.array(factor_decode(cols['integrated_snn_res.0.1']),dtype=object)
ncount=np.array(cols['nCount_RNA'].value,dtype=float)
assert len(groups)==n_cells

# published cluster mapping, then common-six mapping
cluster_to_ct={'0':'Cancer_epi','1':'Tcells','2':'Cancer_epi_cycling','3':'TAM','4':'Plasma_cells','5':'CAF','6':'Bcells','7':'DC','8':'Endothelial'}
ct_to_src={'Cancer_epi':'Cancer','Cancer_epi_cycling':'Cancer','Tcells':'Tcell','TAM':'Myeloid','DC':'Myeloid','Plasma_cells':'Bcell','Bcells':'Bcell','CAF':'Fibroblast','Endothelial':'Endothelial'}
sources=np.array([ct_to_src[cluster_to_ct[c]] for c in clusters],dtype=object)
source_order=['Tcell','Bcell','Myeloid','Fibroblast','Endothelial','Cancer']
sample_order=sorted(set(groups.tolist()))

# registry / coverage
registry=json.load(open(REG))
all_target=sorted(set(g for r in registry for g in r['genes'] if g in gene_to_idx))
target_rows=np.array([gene_to_idx[g] for g in all_target],dtype=np.int32)
target_index={g:j for j,g in enumerate(all_target)}
row_to_target=np.full(n_genes,-1,dtype=np.int32); row_to_target[target_rows]=np.arange(len(target_rows),dtype=np.int32)

# unit indexing: each sample x source
units=[]; unit_index={}
for s in sample_order:
    for src in source_order:
        unit_index[(s,src)]=len(units); units.append((s,src))
cell_unit=np.array([unit_index[(g,src)] for g,src in zip(groups,sources)],dtype=np.int32)
cell_counts=np.bincount(cell_unit,minlength=len(units)).astype(int)
total_counts=np.bincount(cell_unit,weights=ncount,minlength=len(units)).astype(float)
# sample bulk units
sample_index={s:i for i,s in enumerate(sample_order)}
cell_sample=np.array([sample_index[g] for g in groups],dtype=np.int32)
bulk_total=np.bincount(cell_sample,weights=ncount,minlength=len(sample_order)).astype(float)
bulk_cell_counts=np.bincount(cell_sample,minlength=len(sample_order)).astype(int)

# sparse vectors as memmap
I=np.memmap(RAW,dtype='>i4',mode='r',offset=i_proxy.offset,shape=(i_proxy.length,))
X=np.memmap(RAW,dtype='>f8',mode='r',offset=x_proxy.offset,shape=(x_proxy.length,))
# sanity check selected cells nCount
for c in [0,1,100,1000,n_cells-1]:
    sx=float(np.asarray(X[p_arr[c]:p_arr[c+1]],dtype=np.float64).sum())
    if abs(sx-ncount[c])>1e-6:
        raise RuntimeError(f'nCount mismatch cell {c}: {sx} vs {ncount[c]}')

agg=np.zeros((len(all_target),len(units)),dtype=np.float64)
bulk_agg=np.zeros((len(all_target),len(sample_order)),dtype=np.float64)
chunk_cells=1000
for start in range(0,n_cells,chunk_cells):
    end=min(n_cells,start+chunk_cells)
    lo,hi=int(p_arr[start]),int(p_arr[end])
    ii=np.asarray(I[lo:hi],dtype=np.int32)
    ti=row_to_target[ii]
    mask=ti>=0
    if not np.any(mask): continue
    lens=np.diff(p_arr[start:end+1]).astype(np.int64)
    col_idx=np.repeat(np.arange(start,end,dtype=np.int32),lens)
    sel_cols=col_idx[mask]; sel_ti=ti[mask]; vals=np.asarray(X[lo:hi],dtype=np.float64)[mask]
    np.add.at(agg,(sel_ti,cell_unit[sel_cols]),vals)
    np.add.at(bulk_agg,(sel_ti,cell_sample[sel_cols]),vals)
    if start%10000==0: print('processed cells',start,'/',n_cells,flush=True)

# pseudobulk log2(CPM+1)
with np.errstate(divide='ignore',invalid='ignore'):
    cpm=agg/total_counts[None,:]*1e6
    pb=np.log2(cpm+1)
    bulk_cpm=bulk_agg/bulk_total[None,:]*1e6
    bulk_pb=np.log2(bulk_cpm+1)
np.savez('/mnt/data/heldout_parts/heldout_results/pseudobulk_selected.npz', pb=pb, bulk_pb=bulk_pb, agg=agg, bulk_agg=bulk_agg, cell_counts=cell_counts, total_counts=total_counts, bulk_total=bulk_total, bulk_cell_counts=bulk_cell_counts, all_target=np.array(all_target,dtype=object), sample_order=np.array(sample_order,dtype=object), source_order=np.array(source_order,dtype=object))

# save unit QC
qc=pd.DataFrame(units,columns=['sample','source'])
qc['n_cells']=cell_counts; qc['total_counts']=total_counts; qc['eligible_ge10']=qc['n_cells']>=10
qc.to_csv(f'{OUT}/sample_source_qc.csv',index=False)

# source-level mean expression, equal patient weight among eligible units
source_mean=np.full((len(all_target),len(source_order)),np.nan)
source_npat=[]
for j,src in enumerate(source_order):
    idx=[unit_index[(s,src)] for s in sample_order]
    elig=np.array([cell_counts[k]>=10 for k in idx])
    source_npat.append(int(elig.sum()))
    source_mean[:,j]=np.nanmean(pb[:,np.array(idx)[elig]],axis=1)

# compute signature profiles
profile_rows=[]
summary_rows=[]
for r in registry:
    present=[g for g in r['genes'] if g in target_index]
    n=len(r['genes']); cov=len(present)/n
    pass_cov=(len(present)==n if n<=3 else (len(present)>=2 and cov>=0.70))
    if not pass_cov:
        summary_rows.append({'signature':r['signature'],'n_genes':n,'n_present':len(present),'coverage':cov,'coverage_pass':False})
        continue
    ridx=np.array([target_index[g] for g in present],dtype=int)
    gm=source_mean[ridx,:]
    denom=gm.sum(axis=1)
    valid=denom>0
    shares=np.where(valid[:,None],gm/denom[:,None],np.nan)
    prof=np.nanmean(shares,axis=0)
    prof=prof/np.nansum(prof)
    for src,val in zip(source_order,prof): profile_rows.append({'signature':r['signature'],'source':src,'balanced_share_common6':float(val)})
    dom=source_order[int(np.nanargmax(prof))]
    summary_rows.append({'signature':r['signature'],'n_genes':n,'n_present':len(present),'coverage':cov,'coverage_pass':True,'dominant_source':dom,'dominant_share':float(np.nanmax(prof))})

prof_df=pd.DataFrame(profile_rows); prof_df.to_csv(f'{OUT}/heldout_common6_profiles.csv',index=False)
sum_df=pd.DataFrame(summary_rows); sum_df.to_csv(f'{OUT}/heldout_signature_summary.csv',index=False)

# intended source mapping from frozen route specification, collapsed to common-six
intended={
'TIS18':['Tcell'], 'Chemokine12':['Tcell','Bcell','Myeloid'], 'GeparSixto12':['Tcell','Bcell','Myeloid'],
'IFNG4':['Tcell'],'CYT2':['Tcell'],'GeparNuevo_APM_IFN7':['Cancer','Myeloid','Bcell'],'Blenman_ImmuneRich_pCR5':['Tcell','Bcell'],
'TLS_ST30':['Bcell'],'Bassez_CD8_Expansion5':['Tcell'],'Bassez_CD4_Th1_Tfh3':['Tcell'],'Bassez_PreEffectorMemory2':['Tcell'],
'Bassez_InhibitoryMac2':['Myeloid'],'Zhang_SPP1_TREM2_NR4':['Myeloid'],'Zhang_CXCL9_MMP9_R3':['Myeloid'],'Zhang_FCN1_Monocyte3':['Myeloid'],
'Zhang_SuppressiveMyeloid3':['Myeloid'],'Hammerl_Inflamed10':['Tcell','Bcell','Myeloid'],'Hammerl_Excluded8':['Fibroblast'],
'Croizer_ECMmyCAF2':['Fibroblast'],'Croizer_TGFbmyCAF2':['Fibroblast'],'Croizer_Detox_iCAF2':['Fibroblast'],'Tumor_MHCII_Operational4':['Cancer'],
'cDC1_Breast_Operational2':['Myeloid']}

# CSI heldout
csi_rows=[]
for _,row in sum_df.iterrows():
    sig=row.signature
    if not bool(row.coverage_pass):
        csi_rows.append({'signature':sig,'coverage_pass':False,'CSI':np.nan}); continue
    pr=prof_df[prof_df.signature==sig].set_index('source')['balanced_share_common6']
    csi=float(pr.loc[intended[sig]].sum())
    csi_rows.append({'signature':sig,'coverage_pass':True,'CSI':csi,'source_class':'high intended-source specificity' if csi>=.70 else ('intermediate intended-source preference' if csi>=.50 else 'shared/off-target'),'dominant_source':row.dominant_source,'dominant_share':row.dominant_share})
csi_df=pd.DataFrame(csi_rows); csi_df.to_csv(f'{OUT}/heldout_CSI.csv',index=False)

# ADI/SSI single-source only (one intended common6 source), patient-level; >=10 source cells
as_rows=[]
boot_rows=[]
rng=np.random.default_rng(20260809)
for r in registry:
    sig=r['signature']; present=[g for g in r['genes'] if g in target_index]; n=len(r['genes']); cov=len(present)/n
    pass_cov=(len(present)==n if n<=3 else (len(present)>=2 and cov>=.70))
    if not pass_cov or len(intended[sig])!=1: continue
    src=intended[sig][0]; srcj=source_order.index(src)
    # relevant patient-source units
    uidx=np.array([unit_index[(s,src)] for s in sample_order],dtype=int)
    elig=cell_counts[uidx]>=10
    if elig.sum()<5: continue
    ridx=np.array([target_index[g] for g in present],dtype=int)
    # bulk/state z-mean separately across eligible patients using frozen genes
    b=bulk_pb[ridx,:][:,elig].T  # patients x genes
    st=pb[ridx,:][:,uidx[elig]].T
    bz=zscore_cols(b); sz=zscore_cols(st)
    bscore=np.nanmean(bz,axis=1); sscore=np.nanmean(sz,axis=1)
    # abundance fraction among all cells
    all_counts_by_sample=np.array([bulk_cell_counts[sample_index[s]] for s in sample_order])
    abund=np.array([cell_counts[unit_index[(s,src)]]/all_counts_by_sample[sample_index[s]] for s in sample_order])[elig]
    ADI=partial_r2(bscore,abund,sscore); SSI=partial_r2(bscore,sscore,abund); delta=SSI-ADI
    rr=np.corrcoef(abund,sscore)[0,1] if len(abund)>2 and np.std(abund)>0 and np.std(sscore)>0 else np.nan
    vif=1/(1-rr**2) if np.isfinite(rr) and abs(rr)<1 else np.inf
    samples=np.array(sample_order,dtype=object)[elig]
    as_rows.append({'signature':sig,'intended_source':src,'n_patients':int(elig.sum()),'ADI':ADI,'SSI':SSI,'delta_SSI_minus_ADI':delta,'abundance_state_r':rr,'VIF':vif,'samples':';'.join(samples)})
    # patient bootstrap; recompute z-scores within bootstrap sample to mimic resampled analysis
    vals=[]
    npt=int(elig.sum())
    for biter in range(1000):
        idx=rng.integers(0,npt,size=npt)
        bb=b[idx,:]; ss=st[idx,:]; aa=abund[idx]
        bz2=zscore_cols(bb); sz2=zscore_cols(ss)
        bs=np.nanmean(bz2,axis=1); stsc=np.nanmean(sz2,axis=1)
        ad=partial_r2(bs,aa,stsc); si=partial_r2(bs,stsc,aa)
        vals.append((ad,si,si-ad))
    arr=np.array(vals,float)
    boot_rows.append({'signature':sig,'ADI_CI_low':np.nanpercentile(arr[:,0],2.5),'ADI_CI_high':np.nanpercentile(arr[:,0],97.5),'SSI_CI_low':np.nanpercentile(arr[:,1],2.5),'SSI_CI_high':np.nanpercentile(arr[:,1],97.5),'delta_CI_low':np.nanpercentile(arr[:,2],2.5),'delta_CI_high':np.nanpercentile(arr[:,2],97.5),'P_SSI_gt_ADI':np.nanmean(arr[:,2]>0)})

as_df=pd.DataFrame(as_rows); boot_df=pd.DataFrame(boot_rows)
if len(as_df): as_df=as_df.merge(boot_df,on='signature',how='left')
as_df.to_csv(f'{OUT}/heldout_ADI_SSI.csv',index=False)

# dump metadata summary
meta={'n_genes':n_genes,'n_cells':n_cells,'samples':sample_order,'source_n_patients_ge10':dict(zip(source_order,source_npat)),'n_target_genes_present':len(all_target)}
json.dump(meta,open(f'{OUT}/metadata_summary.json','w'),indent=2)
print('DONE',meta)
print(qc.to_string(index=False))
print('\nCSI')
print(csi_df.to_string(index=False))
print('\nADI/SSI')
print(as_df.to_string(index=False))
