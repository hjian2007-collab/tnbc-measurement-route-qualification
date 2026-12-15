"""Prepare a compact baseline-only count array, without outcome fields."""
from pathlib import Path
import csv,hashlib,sys,json
import h5py,numpy as np,pandas as pd,scipy.sparse as sp,openpyxl
ROOT=Path(__file__).resolve().parents[1]
D=ROOT/'data'
NAMES=['Bassez_CD8_Expansion5','Zhang_CXCL9_MMP9_R3','Croizer_ECMmyCAF2']
SOURCES=['T','B','Myeloid','Fibroblast','Endothelial','Cancer']
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def one(path,pattern):
    files=sorted(path.glob(pattern));assert len(files)==1,files
    return files[0]
def cat(h,key):
    v=h['obs/'+key]; c=v['codes'][:]; assert (c>=0).all()
    return v['categories'].asstr()[:][c]
def prepare(folder,registry):
    files=[one(folder,'GSE246613_'+p) for p in ('immune_qualification_subset*.h5ad','nonimmune_qualification_subset*.h5ad','nonimmune_RAW_selected_counts*.npz','nonimmune_RAW_genes.csv','nonimmune_RAW_cell_ids.csv.gz')]
    book=openpyxl.load_workbook(registry,read_only=True,data_only=True)
    rows=list(book['Gene_Membership'].values)
    genes=[[r[2] for r in rows if r[1]==name] for name in NAMES]
    assert list(map(len,genes))==[5,3,2]
    data=[]; meta={'sha256':{p.name:sha(p) for p in files+[registry]},'genes':dict(zip(NAMES,genes)),'sources':SOURCES}
    for i,path in enumerate(files[:2]):
        with h5py.File(path,'r') as h:
            names=h['var/_index'].asstr()[:].tolist()
            assert len(set(names))==len(names)==174
            cells=h['obs/_index'].asstr()[:];assert len(set(cells))==len(cells)
            if i==0:
                g=h['X']; assert g.attrs['encoding-type']=='csr_matrix'
                x=sp.csr_matrix(tuple(g[k][:] for k in ('data','indices','indptr')),shape=tuple(g.attrs['shape']))
                source=pd.Series(cat(h,'celltype')).map({'myeloid':2,'Bcell':1,'Tcell':0}).fillna(-1).values.astype(int)
                nonmal=np.zeros_like(source,bool)
            else:
                x=sp.load_npz(files[2]).tocsr()
                assert np.array_equal(pd.read_csv(files[4]).cell_id.values,cells)
                assert pd.read_csv(files[3]).gene_symbol.tolist()==names
                source=pd.Series(cat(h,'celltype_new')).map({'Fibroblasts':3,'Endothelial':4,'Epithelial':5}).fillna(-1).values.astype(int)
                nonmal=(source==5)&(cat(h,'subtype_new')!='cancer cells')
            assert x.shape==(len(cells),174)
            assert (x.data>=0).all() and np.equal(x.data,np.rint(x.data)).all()
            panel=x.sum(axis=1).A1;total=h['obs/total_counts'][:]
            assert (total>=panel).all() and (total>0).all() and (total==np.round(total)).all()
            b=cat(h,'treatment')=='Base';d=cat(h,'cohort')
            meta[['immune','nonimmune'][i]]=dict(size=list(x.shape),baseline=int(b.sum()),baseline_ids=len(set(d[b])),max_raw=int(x.max()),zero_panel=int((panel[b]==0).sum()))
            loc=[names.index(g) for gs in genes for g in gs]
            data.append((d[b],source[b],nonmal[b],np.column_stack((x[b][:,loc].toarray(),total[b],panel[b])).astype(np.int32),cells[b]))
    assert not set(data[0][4]).intersection(data[1][4])
    ids=sorted(set(data[0][0])&set(data[1][0]))
    assert len(ids)==34 and meta['immune']['baseline']==104660
    data=[np.concatenate(v) for v in zip(*data)]
    d,s,nonmal,ct,_=data; keep=np.isin(d,ids)
    meta.update(n_overlap=len(ids),paired_nonimmune_cells=int((keep).sum()-meta['immune']['baseline']),retained_6_sources=int((keep&(s>=0)&~nonmal).sum()),track_pair=[ids.index(n) for n in ['Patient03T1','Patient03T2']])
    code=np.searchsorted(ids,d[keep]).astype(np.int8);src=s[keep].astype(np.int8)
    np.savez_compressed(D/'baseline.npz',counts=ct[keep],source=src,track=code,nonmalignant=nonmal[keep])
    meta['array_sha256']={k:hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest() for k,a in np.load(D/'baseline.npz').items()}
    (D/'provenance.json').write_text(json.dumps(meta,indent=2)+'\n')
    print(json.dumps(meta,indent=2))
if __name__=='__main__': prepare(Path(sys.argv[1]),Path(sys.argv[2]))
