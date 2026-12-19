
import json,sys
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
run=Path(sys.argv[1]); base=run/'base_challenge'; out=run/'challenge'
a=ad.read_h5ad(base/'synthetic_challenge.h5ad'); x=a.X
truth=pd.read_csv(base/'challenge_ground_truth.tsv',sep='\t',keep_default_na=False)
def require(ok,msg):
    if not ok: raise RuntimeError(msg)
require(x.shape==(9540,3000) and sparse.isspmatrix_csr(x) and x.dtype==np.int32 and x.has_canonical_format,'Invalid source counts')
require(truth.cell_id.tolist()==a.obs_names.tolist() and truth.donor_id.tolist()==a.obs.donor_id.astype(str).tolist(),'Truth alignment failure')
d=truth.qc_class.isin(['heterotypic_doublet','homotypic_doublet']).to_numpy(); require(d.sum()==540,'Doublet inventory differs')
rng=np.random.default_rng(180423); y=x.copy(); ledger=[]
before=np.asarray(x.sum(axis=1,dtype=np.int64)).ravel()
for i in np.flatnonzero(d):
    p=float(rng.uniform(.45,.75)); lo,hi=y.indptr[i:i+2]
    y.data[lo:hi]=rng.binomial(y.data[lo:hi],p).astype(np.int32)
    ledger.append({'cell_id':a.obs_names[i],'qc_class':truth.qc_class.iloc[i],'retention_probability':p,'counts_before':int(before[i]),'counts_after':int(y.data[lo:hi].sum(dtype=np.int64))})
y.eliminate_zeros(); y.sort_indices(); after=np.asarray(y.sum(axis=1,dtype=np.int64)).ravel()
require(np.all(after>0) and (y[~d]!=x[~d]).nnz==0 and np.all((x[d]-y[d]).data>=0),'Thinning integrity failure')
require(np.all(after[d]<=before[d]) and int(after.sum())==int(before.sum())-int((before[d]-after[d]).sum()),'Count accounting failure')
a.X=y; a.uns['stress_thinning_seed']=180423; a.write_h5ad(out/'synthetic_challenge.h5ad',compression='gzip')
b=ad.read_h5ad(out/'synthetic_challenge.h5ad')
require(b.obs_names.equals(a.obs_names) and b.var_names.equals(a.var_names) and sparse.isspmatrix_csr(b.X) and b.X.dtype==np.int32 and (b.X!=y).nnz==0,'Stress H5AD roundtrip failed')
require(set(b.obs.columns)=={'donor_id','disease_group','technical_batch'} and set(b.var.columns)=={'mt'},'Truth metadata leaked')
pd.DataFrame(ledger).to_csv(out/'doublet_thinning_ledger.tsv',sep='\t',index=False)
report={'status':'stress_counts_validated','doublets_thinned':int(d.sum()),'non_doublet_rows_unchanged':True,'original_count_total':int(before.sum()),'counts_removed':int((before[d]-after[d]).sum()),'final_count_total':int(after.sum()),'median_doublet_counts_before':float(np.median(before[d])),'median_doublet_counts_after':float(np.median(after[d])),'median_clean_singlet_counts':float(np.median(after[truth.qc_class.to_numpy()=='clean_singlet'])),'exact_sparse_roundtrip':True}
(out/'stress_count_results.json').write_text(json.dumps(report,indent=2)+'\n'); print(json.dumps(report,indent=2))
