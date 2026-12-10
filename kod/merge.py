import pandas as pd, glob, os, re
base="/home/claude/pool"; out="/home/claude/results"
rd=lambda f,suf: pd.read_csv(f,dtype=str).assign(group=os.path.basename(f).replace(suf,""))
vf=[f for f in sorted(glob.glob(base+"/*_values.csv"))]
vals=pd.concat([rd(f,"_values.csv") for f in vf],ignore_index=True)
papers=pd.concat([rd(f,"_papers.csv") for f in sorted(glob.glob(base+"/*_papers.csv"))],ignore_index=True)
figs=pd.concat([rd(f,"_figures.csv") for f in sorted(glob.glob(base+"/*_figures.csv"))],ignore_index=True)
pil=pd.read_csv(out+"/pilot_values_all.csv",dtype=str)
pil=pil[~pil.paper_id.isin(["10.1111/ijfs.17287","10.1016/j.foodhyd.2023.109429"])]
pil=pil.rename(columns={"solubility_pct":"value","assay":"method"}).assign(property="solubility_pct",unit="%",read_mode="pilot (audited)",group="pilot")
vals=pd.concat([vals,pil[[c for c in pil.columns if c in vals.columns]]],ignore_index=True)
for c in vals.columns: vals[c]=vals[c].str.strip()
fix={"10.1271/bbb1961.49.3501":"10.1080/00021369.1985.10867297"}
for c in ("doi","paper_id"): vals[c]=vals[c].replace(fix)
def flagger(df):
    df["flag"]=""
    def add(m,t): df.loc[m,"flag"]=(df.loc[m,"flag"]+";"+t).str.strip(";")
    nt=df.notes.fillna("")
    add(nt.str.contains(r"verify|uncertain|garbled|guess|contradict|disagree|flag|presum|assum|unverified",case=False),"agent_doubt")
    add(nt.str.contains("recombinant",case=False)|df.protein.fillna("").str.contains("recombinant|rBLG|sBLG|yBLG|RCA|RCB|rCN",case=False),"recombinant")
    add(df.protein.fillna("").str.contains("isolate|concentrate|extract|mixture|caseinate|whey|F1|F2|F3|-rich|LPC|PPC|PPI|SPI",case=False),"mixture")
    pur=pd.to_numeric(df.purity_pct.fillna("").str.extract(r"(\d+\.?\d*)")[0],errors="coerce")
    add(pur<85,"purity_below_85"); add(pur.isna(),"purity_unknown")
    add(df.value.isna()|(df.value==""),"no_value")
    df["src"]=df.doi.where(df.doi.notna()&(df.doi!=""),df.paper_id).str.lower()
    return add
add=flagger(vals)
vals.loc[vals.read_mode.eq("summary"),"flag"]=(vals.flag+";summary_read").str.strip(";")
add(vals.duplicated(["src","protein","property","value","pH","salt_mM","protein_conc_pct"],keep="last"),"duplicate")
clean=vals[~vals.flag.str.contains("duplicate|no_value")]
raw=clean[clean.read_mode.isin(["raw","pilot (audited)"])]
strict=raw[~raw.flag.str.contains("agent_doubt|purity_below_85|mixture|purity_unknown")]
# digitised
df=[f for f in sorted(glob.glob(base+"/dig_*.csv")) if re.search(r"dig_\d+\.csv$",f)]
dig=pd.concat([rd(f,".csv") for f in df],ignore_index=True)
for c in dig.columns: dig[c]=dig[c].astype(str).str.strip().replace({"nan":""})
dig["value_source"]="figure_digitised"; dig["read_mode"]="digitised"
addd=flagger(dig)
addd(dig.doi.str.contains("lwt.2020.110842",case=False)|dig.first_author.str.contains("Lajnaf",case=False),"source_self_contradictory")
addd(dig.group.eq("dig_12"),"series_identity_unverified")
addd(dig.group.eq("dig_5")&dig.figure.astype(str).str.contains("1B|1C"),"overlay_not_checked")
addd(dig.doi.str.contains("foodhyd.2026.113645",case=False),"replot_of_10.1007/s11947-024-03414-z")
dig.loc[dig.group.eq("dig_8")&dig.figure.astype(str).str.contains("4"),"protein_conc_pct"]=""
# fill lupin purity from table-read rows of same paper
lp=vals[vals.src.eq("10.1002/sfp2.70062")].dropna(subset=["purity_pct"]).drop_duplicates("protein").set_index("protein").purity_pct
m=dig.src.eq("10.1002/sfp2.70062")&dig.purity_pct.eq("")
dig.loc[m,"purity_pct"]=dig.loc[m,"protein"].map(lp).fillna("")
dig["vr"]=pd.to_numeric(dig.value,errors="coerce").round(1)
addd(dig.duplicated(["src","protein","property","pH","salt_mM","protein_conc_pct","series","vr"],keep="first"),"duplicate")
digc=dig[~dig.flag.str.contains("duplicate|no_value")]
print("TEXT/TABLE values:",len(clean),"| sources:",clean.src.nunique(),"| protein labels:",clean.protein.nunique())
print("strict core:",len(strict),"rows,",strict.src.nunique(),"sources,",strict.protein.nunique(),"labels")
print("DIGITISED values:",len(digc),"from",digc.src.nunique(),"sources | flagged doubt/contradiction:",digc.flag.str.contains("doubt|contradict|unverified|not_checked|replot").sum())
print("digitised single protein purity>=85, no doubt:",(~digc.flag.str.contains("doubt|contradict|unverified|not_checked|replot|mixture|purity_below_85|purity_unknown")).sum())
print(digc.property.value_counts().to_string())
allv=pd.concat([clean.assign(origin="text_table"),digc.assign(origin="figure")],ignore_index=True)
print("ALL:",len(allv),"| sources:",allv.src.nunique())
g=allv[~allv.flag.str.contains("mixture")].groupby(["protein","property"]).src.nunique()
print("single-protein pairs >=2 sources:",(g>=2).sum(),">=3:",(g>=3).sum(),">=4:",(g>=4).sum())
ae=pd.to_numeric(dig.abs_error,errors="coerce"); print("digitised points with stated value:",ae.notna().sum())
sk=pd.concat([pd.read_csv(f,dtype=str) for f in glob.glob(base+"/dig_*_skipped.csv")],ignore_index=True)
print("skipped entries:",len(sk),"| no-PDF:",sk.reason.fillna("").str.contains("PDF",case=False).sum())
sk[sk.reason.fillna("").str.contains("no PDF|PDF not|not found",case=False)].to_csv(out+"/digitise_missing_pdfs.csv",index=False)
vals.drop(columns="src").to_csv(out+"/protein_pool_values.csv",index=False)
strict.drop(columns="src").to_csv(out+"/protein_pool_strict.csv",index=False)
dig.drop(columns=["src","vr"]).to_csv(out+"/protein_pool_digitised.csv",index=False)
papers.to_csv(out+"/protein_pool_papers.csv",index=False); figs.to_csv(out+"/protein_pool_figures.csv",index=False)
