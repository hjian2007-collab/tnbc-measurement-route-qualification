from common import table, spearman_exact_label_permutation
x=table('S10_TemporalTransfer')
x=x[x['Route'].eq('ecosystem')].copy()
r,p,nperm=spearman_exact_label_permutation(x['Neo differential'].astype(float),x['GSE169 differential'].astype(float))
classes=x['Robust transfer class'].value_counts().to_dict()
print(f'ecosystem n={len(x)}; Spearman rho={r:.6f}; exact P={p:.6f}; permutations={nperm}')
print(classes)
assert len(x)==7 and abs(r-0.7142857142857143)<1e-12 and abs(p-0.0880952380952381)<1e-12
