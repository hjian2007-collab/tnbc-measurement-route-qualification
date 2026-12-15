import argparse, numpy as np, pandas as pd
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--historical',type=Path,required=True);p.add_argument('--recomputed',type=Path,required=True);a=p.parse_args()
for n in ['Phase3_summary_v2.csv','Phase3_generic_proxy_performance_v2.csv','Phase3_interaction_proxy_performance_v2.csv']:
 x=pd.read_csv(a.historical/n);y=pd.read_csv(a.recomputed/n);assert x.shape==y.shape and list(x)==list(y)
 for c in x:
  if pd.api.types.is_numeric_dtype(x[c]): np.testing.assert_allclose(x[c],y[c],rtol=1e-10,atol=1e-12,equal_nan=True)
  else: assert x[c].equals(y[c])
 print(n, 'PASS',x.shape)
