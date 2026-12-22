"""Does any subgroup (type, entrance, century, size, combinations) have an alignment of its own?
Labels are permuted within 500 m squares, so the local layout is kept. Writes data/subcategory_tests.csv."""
import json,numpy as np,pandas as pd
from pathlib import Path
R=Path(__file__).resolve().parents[1]; Z=pd.read_csv(R/"data/bagan_monuments.csv"); D=Z[Z.turn.abs().le(35)&Z.N_km.notna()&Z.E_km.notna()].reset_index(drop=True); x=D.turn.values
sq=np.floor(D.N_km/.5)*1000+np.floor(D.E_km/.5); idx=list(D.groupby(sq).indices.values()); f=next(q for q in(R/"site/celestial.json",R/"celestial.json") if q.exists()); ev=[(e["label"],e["azimuth_turn"]) for e in json.load(open(f))["events"] if e["kind"]!="star"]; A=np.array([a for _,a in ev])
t=~D.plan_type.isin(["Stupa","Mound","Other"])&~D.plan_type.str.contains("onast"); G={f"type: {k}":D.plan_type==k for k in sorted(D.plan_type.unique())}
G|={f"temples, entrance {e}":t&(D.entrance==e) for e in "ENWS"}|{f"temples, {c}th c.":t&(D.century==c) for c in(11,12,13,14)}|{f"temples, {s}":t&(D["size"]==s) for s in("small","medium","large","very large")}
G|={f"{k} / {e}":(D.plan_type==k)&(D.entrance==e) for k in("Single-door shrine","Shrine with entrance hall","Shrine with side doors","Temple around a solid core") for e in "ENW"}|{f"{k} / {c}th c.":(D.plan_type==k)&(D.century==c) for k in("Single-door shrine","Temple around a solid core") for c in(12,13)}
G={k:v.values.astype(float) for k,v in G.items() if v.sum()>=15}; N=list(G); M=np.array([G[k] for k in N]); n=M.sum(1); near=(np.abs(x[:,None]-A)<=1.5).astype(float)
def st(y,q): mu=M@y/n; return mu,np.sqrt(np.maximum(M@(y*y)/n-mu**2,0)),M@q
o=st(x,near); r=np.random.default_rng(11); B=5000; S=[]
for _ in range(B):
    p=np.arange(len(x))
    for i in idx: p[i]=r.permutation(i)
    S.append(st(x[p],near[p]))
m,s,e=(np.array([q[k] for q in S]) for k in range(3)); pc=lambda c:(c.sum(0)+1)/(B+1); em,es=e.mean(0),np.maximum(e.std(0),.7); z=(o[2]-em)/es; j=z.argmax(1)
P=dict(p_mean=pc(np.abs(m-m.mean(0))>=np.abs(o[0]-m.mean(0))),p_tighter=pc(s<=o[1]),p_event=pc(((e-em)/es).max(2)>=z.max(1)))
def bh(p): q=np.argsort(p); v=np.minimum.accumulate((p[q]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]; w=np.empty(len(p)); w[q]=np.minimum(v,1); return w
T=pd.DataFrame(dict(group=N,n=n.astype(int),mean=o[0].round(1),mean_expected=m.mean(0).round(1),sd=o[1].round(1),sd_expected=s.mean(0).round(1),best_event=[ev[k][0] for k in j],observed=[int(o[2][i,k]) for i,k in enumerate(j)],expected=[round(em[i,k],1) for i,k in enumerate(j)]))
for k,v in P.items(): T[k]=v.round(4); T[k.replace("p_","q_")]=bh(v).round(3)
T.to_csv(R/"data/subcategory_tests.csv",index=False); print(len(T),"groups; q<=0.05:",{k:T.group[T[k]<=.05].tolist() for k in("q_mean","q_tighter","q_event")},"smallest p_event",P["p_event"].min().round(3),"means",T["mean"].min(),T["mean"].max())
