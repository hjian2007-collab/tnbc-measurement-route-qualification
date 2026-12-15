"""Build verified cell arrays directly from decompressed GSE246613 H5AD files.
The alternate --subsets path uses the archived 174-gene matrices. Both paths
must match every frozen array, including row order. No phenotype fields read.
"""
from pathlib import Path
import json,hashlib,argparse,tempfile,os
import h5py,numpy as np,pandas as pd
from scipy import sparse
D=Path(__file__).resolve().parent/'data'
meta=json.loads((D/'provenance.json').read_text())
genes=[g for a in meta['genes'].values() for g in a]
panel=(D/'panel.txt').read_text().splitlines()
def getstr(obj):
    if isinstance(obj,h5py.Dataset):return obj.asstr()[:]
    ix=obj['codes'][:]
    if (ix<0).any():raise ValueError('Missing metadata')
    return obj['categories'].asstr()[:][ix]
def index(g):
    key=g.attrs.get('_index','_index')
    if isinstance(key,bytes):key=key.decode()
    return getstr(g[key])
def matrix(X,cols):
    if isinstance(X,h5py.Dataset):
        order=np.argsort(cols)
        return sparse.vstack([sparse.csr_matrix(X[k:k+2048,np.array(cols)[order]][:,np.argsort(order)]) for k in range(0,len(X),2048)],format='csr')
    tag=X.attrs['encoding-type']
    if isinstance(tag,bytes):tag=tag.decode()
    ip=X['indptr'][:];m,n=map(int,X.attrs['shape'])
    def block(i,j,kind,shape):
        a,b=ip[i],ip[j]
        return kind((X['data'][a:b],X['indices'][a:b],ip[i:j+1]-a),shape=shape)
    if tag=='csc_matrix':return sparse.hstack([block(k,k+1,sparse.csc_matrix,(m,1)) for k in cols],format='csr')
    if tag!='csr_matrix':raise ValueError(tag)
    return sparse.vstack([block(i,min(i+8192,m),sparse.csr_matrix,(min(8192,m-i),n))[:,cols] for i in range(0,m,8192)],format='csr')
def one(path,pattern):
    v=list(path.glob('GSE246613_'+pattern))
    if len(v)!=1:raise FileNotFoundError((pattern,v))
    return v[0]
def load(path,i,subset):
    source=['PembroRT_immune_R100_final.h5ad','PembroRT_non_immune_cells.h5ad'][i]
    if subset:source=['immune','nonimmune'][i]+'_qualification_subset*.h5ad'
    with h5py.File(one(path,source),'r') as h:
        obs=h['obs'];ids=index(obs)
        assert len(set(ids))==len(ids)
        if subset and i:
            assert np.array_equal(pd.read_csv(one(path,'nonimmune_RAW_cell_ids.csv.gz')).cell_id.values,ids)
            assert pd.read_csv(one(path,'nonimmune_RAW_genes.csv')).gene_symbol.tolist()==panel
            x=sparse.load_npz(one(path,'nonimmune_RAW_selected_counts*.npz')).tocsr()
        else:
            g=h['raw'] if i else h
            var=index(g['var']).tolist()
            assert all(var.count(a)==1 for a in panel)
            x=matrix(g['X'],[var.index(a) for a in panel])
        assert x.shape==(len(ids),174)
        assert np.isfinite(x.data).all() and (x.data>=0).all() and (x.data==np.rint(x.data)).all()
        n=obs['total_counts'][:];tot=x.sum(axis=1).A1
        assert (n>0).all() and (n>=tot).all() and (n==np.rint(n)).all()
        base=getstr(obs['treatment'])=='Base'
        track=getstr(obs['cohort'])
        if i:
            src=pd.Series(getstr(obs['celltype_new'])).map({'Fibroblasts':3,'Endothelial':4,'Epithelial':5}).fillna(-1).to_numpy(dtype='int8')
            benign=(src==5)&(getstr(obs['subtype_new'])!='cancer cells')
        else:
            src=pd.Series(getstr(obs['celltype'])).map({'Tcell':0,'Bcell':1,'myeloid':2}).fillna(-1).to_numpy(dtype='int8')
            benign=np.zeros(len(src),bool)
        vals=np.column_stack((x[base][:,[panel.index(a) for a in genes]].toarray(),n[base],tot[base])).astype('int32')
        return track[base],src[base],benign[base],vals,ids[base]
def build(path,subset):
    a,b=load(path,0,subset),load(path,1,subset)
    assert not set(a[4]).intersection(b[4])
    labels=sorted(set(a[0]).intersection(b[0]))
    t,s,n,x,_=map(np.concatenate,zip(a,b));use=np.isin(t,labels)
    arrays=dict(counts=x[use],source=s[use],track=np.searchsorted(labels,t[use]).astype('int8'),nonmalignant=n[use])
    for k,v in arrays.items():
        digest=hashlib.sha256(v.tobytes()).hexdigest()
        if digest!=meta['array_sha256'][k]:raise ValueError('Frozen array mismatch: '+k)
        print(k,v.shape,digest)
    with tempfile.TemporaryDirectory(dir=D) as tmp:
        fname=Path(tmp)/'baseline.npz';np.savez_compressed(fname,**arrays)
        os.replace(fname,D/'baseline.npz')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('input_folder',type=Path)
    ap.add_argument('--subsets',action='store_true')
    args=ap.parse_args()
    build(args.input_folder,args.subsets)
