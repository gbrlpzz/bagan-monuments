"""Do neighbouring monuments share an axis, and do the shared axes match sun or moon events?
Clusters: buildings linked when at most 60 m apart, at least 8 buildings. Writes data/clusters.csv."""
import json,numpy as np,pandas as pd
from pathlib import Path
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
R=Path(__file__).resolve().parents[1]; EPS,MIN,TOL=60,8,1.5
d=pd.read_csv(R/"data/bagan_monuments.csv"); D=d[d.turn.abs().le(35)&d.N_km.notna()&d.E_km.notna()].reset_index(drop=True)
X=D[["E_km","N_km"]].values*1000; x=D.turn.values; p=cKDTree(X).query_pairs(EPS,output_type="ndarray")
_,l=connected_components(coo_matrix((np.ones(len(p)),(p[:,0],p[:,1])),shape=(len(X),)*2),directed=False); k=np.flatnonzero(np.bincount(l)>=MIN)
i=np.isin(l,k); L=l[i]; dev=lambda y:np.median(np.abs(y-pd.Series(y).groupby(L).transform("median").values)); r=np.random.default_rng(5); w=dev(x[i]); sh=np.array([dev(r.permutation(x[i])) for _ in range(5000)])
f=next(q for q in(R/"site/celestial.json",R/"celestial.json") if q.exists()); E=np.array([e["azimuth_turn"] for e in json.load(open(f))["events"] if e["kind"]!="star"])
mu=np.array([np.median(x[l==c]) for c in k]); hit=lambda m:(np.abs(m[:,None]-E).min(1)<=TOL).sum(); nul=np.array([hit(r.normal(mu.mean(),mu.std(ddof=1),len(mu))) for _ in range(10000)])
print(f"{len(k)} clusters, {i.sum()} buildings; median deviation from the cluster axis {w:.1f}, shuffled {sh.mean():.1f}, p {((sh<=w).sum()+1)/5001:.4f}")
print(f"cluster axes within {TOL} deg of a sun or moon event: {hit(mu)} of {len(k)}, expected {nul.mean():.1f}, p {((nul>=hit(mu)).sum()+1)/10001:.2f}; range of axes {np.percentile(mu,[5,95]).round(1)}")
pd.DataFrame([dict(cluster=j+1,n=int((l==c).sum()),N_km=round(D.N_km[l==c].mean(),3),E_km=round(D.E_km[l==c].mean(),3),axis=round(float(np.median(x[l==c])),1),median_deviation=round(float(np.median(np.abs(x[l==c]-np.median(x[l==c])))),1),monuments=" ".join(map(str,D.num[l==c]))) for j,c in enumerate(k)]).to_csv(R/"data/clusters.csv",index=False)
