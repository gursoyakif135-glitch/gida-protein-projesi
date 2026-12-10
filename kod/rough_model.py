import pandas as pd, numpy as np, re
pk=dict(Nt=9.0,Ct=3.2,K=10.5,R=12.4,H=6.5,D=3.9,E=4.1,C=8.3,Y=10.1)
def charge(s,ph):
    c=1/(1+10**(ph-pk["Nt"]))-1/(1+10**(pk["Ct"]-ph))
    for a in "KRH": c+=s.count(a)/(1+10**(ph-pk[a]))
    for a in "DECY": c-=s.count(a)/(1+10**(pk[a]-ph))
    return c
KD=dict(A=1.8,R=-4.5,N=-3.5,D=-3.5,C=2.5,Q=-3.5,E=-3.5,G=-0.4,H=-3.2,I=4.5,L=3.8,K=-3.9,M=1.9,F=2.8,P=-1.6,S=-0.8,T=-0.7,W=-0.9,Y=-1.3,V=4.2)
seq={}
for b in open("protein_dizileri/diziler.fasta").read().split(">")[1:]:
    h,*l=b.split("\n"); seq[h.split("|")[0]]="".join(l)
a=pd.read_csv("protein_dizileri/adaylar.tsv",sep="\t",dtype=str)
# pool label matching: (regex on protein, regex on species) -> sequence label
M=[("legumin","pisum|pea","pea legumin"),("vicilin","pisum|pea","pea vicilin"),("albumin|PA1|PA2","pisum|pea","pea albumin"),
("lactoglobulin","","beta-lactoglobulin"),("beta-casein|β-casein","bos|bovine|cow|milk","beta-casein"),("beta-casein","capra|goat","beta-casein goat"),
("s1-casein","","alphas1-casein"),("lactalbumin","camel","alpha-lactalbumin camel"),("lactalbumin","bos|bovine|cow","alpha-lactalbumin"),
("ovalbumin","","ovalbumin"),("ovotransferrin|conalbumin","","ovotransferrin"),("lysozyme","","lysozyme"),("lactoferrin","","lactoferrin"),
("patatin","","patatin"),("glycinin|11S","glycine|soy","soy glycinin"),("conglycinin|7S","glycine|soy","soy beta-conglycinin"),
("cruciferin","","cruciferin"),("napin","","napin"),("legumin|11S","faba|vicia","faba legumin"),("vicilin|7S","faba|vicia","faba vicilin"),
("legumin","cicer|chickpea","chickpea legumin"),("arachin","","peanut arachin"),("albumin","helianthus|sunflower","sunflower 2S albumin"),
("albumin|conlinin","linum|flax","flax conlinin"),("rubisco","","RuBisCO large chain"),("serum albumin|BSA","","serum albumin"),("phaseolin","","phaseolin")]
v=pd.concat([pd.read_csv("protein_pool_values.csv",dtype=str).assign(origin="text"),pd.read_csv("protein_pool_digitised.csv",dtype=str).assign(origin="fig")],ignore_index=True)
v=v[~v.flag.fillna("").str.contains("duplicate|no_value|mixture|recombinant|contradict")]
v["src"]=v.doi.fillna(v.paper_id).str.lower()
def lab(r):
    p=str(r.protein); s=str(r.species)+" "+p
    if re.search("conarachin|convicilin",p,re.I): return None
    for pr,sr,l in M:
        if re.search(pr,p,re.I) and (not sr or re.search(sr,s,re.I)): return l
v["label"]=v.apply(lab,axis=1)
v["num"]=pd.to_numeric(v.value.astype(str).str.extract(r"(-?\d+\.?\d*)")[0],errors="coerce")
v["ph"]=pd.to_numeric(v.pH.astype(str).str.extract(r"^(\d+\.?\d*)$")[0],errors="coerce")
m=v[v.label.notna()&v.num.notna()]
print("matched rows:",len(m),"of",len(v),"| labels:",m.label.nunique())
rep={l:g.sort_values("reviewed",ascending=False).accession.tolist() for l,g in a.groupby("etiket")}
def feat(l,ph):
    ss=[seq[x] for x in rep[l][:5]]
    return np.median([charge(s,ph)/len(s)*100 for s in ss])
# 1) solubility vs net charge per 100 residues at measurement pH
s=m[(m.property=="solubility_pct")&m.ph.notna()&(m.num.between(0,105))].copy()
s["z"]=s.apply(lambda r:feat(r.label,r.ph),axis=1); s["absz"]=s.z.abs()
print("\nSOLUBILITY rows:",len(s),"proteins:",s.label.nunique(),"sources:",s.src.nunique())
print("Spearman solubility ~ |net charge/100 res|: all =",round(s.num.corr(s.absz,method="spearman"),2))
for l,g in s.groupby("label"):
    if len(g)>=8: print(f"  {l:22s} n={len(g):3d} src={g.src.nunique()} rho={g.num.corr(g.absz,method='spearman'):.2f}")
# leave-one-protein-out: saturating fit sol = 100*(1-exp(-k*absz)) + floor
from itertools import product
def fit(d):
    best=None
    for k,f in product(np.linspace(0.05,3,60),np.linspace(0,60,13)):
        p=f+(100-f)*(1-np.exp(-k*d.absz)); e=((p-d.num)**2).mean()
        if best is None or e<best[0]: best=(e,k,f)
    return best[1:]
err=[];base=[]
for l in s.label.unique():
    tr,te=s[s.label!=l],s[s.label==l]; k,f=fit(tr)
    p=f+(100-f)*(1-np.exp(-k*te.absz)); err+=list((p-te.num).abs()); base+=list((tr.num.mean()-te.num).abs())
print("leave-one-protein-out MAE: charge model =",round(np.mean(err),1),"| predict-the-mean baseline =",round(np.mean(base),1),"(solubility points, %)")
# 2) zeta vs net charge
z=m[(m.property=="zeta_potential_mV")&m.ph.notna()].copy(); z["z"]=z.apply(lambda r:feat(r.label,r.ph),axis=1)
print("\nZETA rows:",len(z),"proteins:",z.label.nunique(),"| Spearman zeta ~ net charge:",round(z.num.corr(z.z,method="spearman"),2),"| sign agreement:",round((np.sign(z.num)==np.sign(z.z)).mean(),2))
# 3) Td per protein vs simple sequence features
t=m[m.property=="denaturation_temp_C"&True if False else m.property.eq("denaturation_temp_C")]
t=t[t.num.between(40,130)].groupby("label").agg(Td=("num","median"),n=("num","size"),src=("src","nunique"),lo=("num","min"),hi=("num","max"))
def sf(l):
    ss=[seq[x] for x in rep[l][:5]]
    return pd.Series(dict(gravy=np.median([np.mean([KD.get(c,0) for c in s]) for s in ss]),cys=np.median([s.count("C")/len(s)*100 for s in ss]),length=np.median([len(s) for s in ss])))
t=t.join(t.index.to_series().apply(sf))
print("\nTd per protein:\n",t.round(2).to_string())
for c in ["gravy","cys","length"]: print("Spearman Td ~",c,":",round(t.Td.corr(t[c],method="spearman"),2))
s.to_csv("rough_solubility_charge.csv",index=False); t.to_csv("rough_Td_features.csv")
