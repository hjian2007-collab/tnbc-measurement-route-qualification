"""Count equal scores at each inclusion boundary and verify the locked rank rule."""
from generate import np,pd,cfg,track,allowed,src,tg,score,parts,X,names,indices,dest
rows=[]
for j,name in enumerate(names):
    for c,ids in enumerate(parts('main'),1):
        t=np.flatnonzero(np.isin(track,ids)&allowed&(src==tg[j]))
        s=score(X[j][t],'main',0)
        (a,b,_),u=indices(j,ids)
        k=len(a);srt=np.sort(s)
        row=dict(signature=name,cohort=c,N=len(t),k=k,shared=u['shared'])
        for what,cut,ix in [('low',srt[k-1],a),('high',srt[-k],b)]:
            mask=s==cut
            taken=int(np.isin(t[mask],ix).sum())
            assert (s[~mask]<cut if what=='low' else s[~mask]>cut).sum()+taken==k
            row[what+'_cut_score']=cut
            row[what+'_tied_total']=int(mask.sum())
            row[what+'_tied_selected']=taken
        rows.append(row)
pd.DataFrame(rows).to_csv(dest/'tie_boundaries.csv',index=False)
