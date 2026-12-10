#!/usr/bin/env python3
"""A1a — tissue/organ-label inference + validation + per-species library counts (Gate A1).
Per the preregistration (docs/analyses/35_preregistration.md). Marker sets are derived from each species'
OWN GFF functional annotations (AHRD Note field) -> no ortholog mapping needed; verifiable. Organ score per
library = mean log2(TPM+1) over the set's genes, z-scored across that species' libraries. Label = argmax,
if top z>=1.0 and (top-2nd)>=0.5, else 'ambiguous'. Validation: per-species hierarchical clustering
(1-Spearman) on top-2000-variable genes -> silhouette + ARI vs labels; marker specificity (Mann-Whitney).
Species with <4 libraries are counted but NOT organ-labelled."""
import os, sys, re, glob, csv
import numpy as np, pandas as pd
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
from scipy.stats import rankdata, mannwhitneyu
from sklearn.metrics import silhouette_score, adjusted_rand_score
sys.path.insert(0,os.path.dirname(__file__))
B="."
EXPR=f"{B}/data/pangenome_expression"; EX=f"{B}/data/pangenome_genomes/extracted"
OUT=f"{B}/results/phase1b_pangenome"
# TPM-file prefix -> extracted-genome prefix (for the GFF)
GFFMAP={"Sabu2":"Sabutiloides","Saet3":"Saethiopicum","Same3":"Samericanum","Sang8":"Sanguivi",
 "Scan1":"Scandidum","Scit1":"Scitrullifolium","Scle2":"Scleistogamum","Setu1":"Setuberosum",
 "Sgig1":"Sgiganteum","Shav1":"Shavanense","Sins1":"Sinsanum","Slin1":"Slinnaeanum",
 "Slyc4":"SlycopersicumM82","Smac3":"Smacrocarpon","Smam1":"Smammosum","Smur2hap1":"SmuricatumHap1",
 "Smur2hap2":"SmuricatumHap2","Spri1":"Sprinophyllum","Spse1":"Spseudolulo","Squi2":"Squitoense",
 "Srob1":"Srobustum","Sstr1":"Sstramoniifolium","Stor1":"Storvum","Svio1":"Sviolaceum"}
MARKERS={  # organ -> regex over the AHRD Note description
 "leaf_green": r"chlorophyll a-b binding|photosystem|ribulose.{0,15}bisphosphate carboxylase",
 "flower":     r"pollen",
 "fruit":      r"polygalacturonase|phytoene synthase|\bexpansin\b|1-aminocyclopropane",
 "root":       r"\broot\b",
 "stem_vasc":  r"\blignin\b|laccase|cinnamoyl",
}
MINLIB=4
def gff_marker_genes(gpref):
    sets={k:set() for k in MARKERS}
    path=f"{EX}/{gpref}_genes.gff3"
    for ln in open(path):
        if ln.startswith("#"): continue
        f=ln.rstrip("\n").split("\t")
        if len(f)<9 or f[2]!="gene": continue
        note=""; m=re.search(r"Note=([^;]*)",f[8]); note=m.group(1) if m else ""
        gid=re.search(r"ID=gene:(\S+?);",f[8]); gid=gid.group(1) if gid else None
        if not gid: continue
        for organ,rx in MARKERS.items():
            if re.search(rx,note,re.I): sets[organ].add(gid)
    return sets
def analyse(tpref):
    df=pd.read_csv(f"{EXPR}/{tpref}_TPM_counts.csv",index_col=0)
    nlib=df.shape[1]
    res=dict(species=GFFMAP[tpref], tpref=tpref, n_lib=nlib)
    if nlib<MINLIB:
        res.update(status="too_few_libs", labels=None); return res
    L=np.log2(df+1.0)
    msets=gff_marker_genes(GFFMAP[tpref])
    res["marker_set_sizes"]={k:len(v & set(df.index)) for k,v in msets.items()}
    # organ score matrix (libraries x organs), z across libraries
    score=pd.DataFrame(index=df.columns)
    for organ,genes in msets.items():
        g=[x for x in genes if x in L.index]
        if len(g)<3: score[organ]=np.nan; continue
        s=L.loc[g].mean(axis=0)
        score[organ]=(s-s.mean())/(s.std(ddof=0)+1e-9)
    valid=[o for o in MARKERS if score[o].notna().all()]
    if not valid:
        res.update(status="no_marker_mapping", labels=None,
                   note="GFF gene IDs do not match TPM gene IDs (annotation/ID-system mismatch)")
        return res
    sv=score[valid]
    labels={}
    for lib in df.columns:
        row=sv.loc[lib].sort_values(ascending=False)
        top=row.index[0]; topz=row.iloc[0]; gap=row.iloc[0]-row.iloc[1] if len(row)>1 else row.iloc[0]
        labels[lib]= top if (topz>=1.0 and gap>=0.5) else "ambiguous"
    res["valid_organs"]=valid
    res["labels"]=labels
    res["n_ambiguous"]=sum(1 for v in labels.values() if v=="ambiguous")
    from collections import Counter
    res["organ_counts"]=dict(Counter(labels.values()))
    # clustering validation on top-2000-variable genes
    v=L.var(axis=1).sort_values(ascending=False)
    top=L.loc[v.index[:2000]]
    # 1 - Spearman distance
    R=np.apply_along_axis(rankdata,0,top.values)  # rank within each library (column)
    C=np.corrcoef(R.T)                            # library x library Spearman
    D=1-C; np.fill_diagonal(D,0.0); D=(D+D.T)/2
    nonamb=[l for l in df.columns if labels[l]!="ambiguous"]
    res["sil"]=res["ari"]=None
    lab_nonamb=[labels[l] for l in nonamb]
    k=len(set(lab_nonamb))
    if len(nonamb)>=4 and k>=2:
        idx=[list(df.columns).index(l) for l in nonamb]
        Dn=D[np.ix_(idx,idx)]
        try: res["sil"]=round(float(silhouette_score(Dn,lab_nonamb,metric="precomputed")),3)
        except Exception: pass
        Z=linkage(squareform(D,checks=False),method="average")
        clusters=fcluster(Z,t=k,criterion="maxclust")
        clab=[clusters[list(df.columns).index(l)] for l in nonamb]
        res["ari"]=round(float(adjusted_rand_score(lab_nonamb,clab)),3)
    # marker specificity (pooled per species): own-organ score higher in own-labelled libs (one-sided MWU)
    spec={}
    for organ in valid:
        own=[score.loc[l,organ] for l in df.columns if labels[l]==organ]
        oth=[score.loc[l,organ] for l in df.columns if labels[l]!=organ and labels[l]!="ambiguous"]
        if len(own)>=2 and len(oth)>=2:
            try: spec[organ]=round(float(mannwhitneyu(own,oth,alternative="greater").pvalue),4)
            except Exception: spec[organ]=None
    res["marker_specificity_p"]=spec
    res["status"]="ok"
    return res
def tomato_positive_control():
    """Tomato (Slyc4) has tissue-LABELLED columns (Heinz/M82 atlas) but a positional matrix with NO gene IDs.
    Validate that tissue structure is recoverable from expression: cluster its libraries (1-Spearman on all
    rows) and compare to the header-derived tissue labels (ARI)."""
    raw=pd.read_csv(f"{EXPR}/Slyc4_TPM_counts.csv")   # no index: columns ARE the libraries
    libs=list(raw.columns)
    def tissue(lib):
        t=re.sub(r"\.\d+$","",lib); t=re.sub(r"^(M82_|Heinz_|Heintz_|evm_)","",t)
        t=re.sub(r"[0-9]+$","",t)
        tl=t.lower()
        if "fruit" in tl: return "fruit"
        if "leaf" in tl or "coty" in tl or "primordia" in tl or "apices" in tl: return "leaf_green"
        if "root" in tl: return "root"
        if "flower" in tl or "anther" in tl or "pollen" in tl or "bud" in tl: return "flower"
        return t
    tlabels=[tissue(l) for l in libs]
    L=np.log2(raw.values.astype(float)+1.0)      # genes(rows) x libraries(cols)
    # keep top-2000 variable rows
    v=np.nanvar(L,axis=1); idx=np.argsort(v)[::-1][:2000]
    M=L[idx,:]
    R=np.apply_along_axis(rankdata,0,M); C=np.corrcoef(R.T); D=1-C; np.fill_diagonal(D,0); D=(D+D.T)/2
    k=len(set(tlabels))
    Z=linkage(squareform(D,checks=False),method="average"); cl=fcluster(Z,t=k,criterion="maxclust")
    ari=adjusted_rand_score(tlabels,cl); sil=silhouette_score(D,tlabels,metric="precomputed")
    from collections import Counter
    return dict(n_lib=len(libs),tissues=dict(Counter(tlabels)),ari_vs_tissue=round(float(ari),3),
                sil_by_tissue=round(float(sil),3))
if __name__=="__main__":
    import json
    prefs=sorted([p for p in GFFMAP if p!="Slyc4"],
                 key=lambda p: -pd.read_csv(f"{EXPR}/{p}_TPM_counts.csv",index_col=0,nrows=0).shape[1])
    results=[]
    tot_lib=tot_nonamb=0
    print(f"{'species':18} {'n_lib':>5} {'labelled%':>9} {'sil':>6} {'ari':>6}  organ_counts")
    for p in prefs:
        r=analyse(p); results.append(r)
        if r["status"]=="ok":
            lab=r["n_lib"]-r["n_ambiguous"]; tot_lib+=r["n_lib"]; tot_nonamb+=lab
            print(f"{r['species']:18} {r['n_lib']:>5} {100*lab/r['n_lib']:>8.0f}% {str(r['sil']):>6} {str(r['ari']):>6}  {r['organ_counts']}")
        else:
            why="<%d libs"%MINLIB if r["status"]=="too_few_libs" else r["status"]
            print(f"{r['species']:18} {r['n_lib']:>5} {'--':>9} {'--':>6} {'--':>6}  ({why}: not labelled)")
    pc=tomato_positive_control()
    print(f"\nPOSITIVE CONTROL (tomato, tissue-labelled headers, positional matrix): {pc['n_lib']} libs; "
          f"tissues={pc['tissues']}; clustering-vs-tissue ARI={pc['ari_vs_tissue']}, silhouette={pc['sil_by_tissue']}")
    ok=[r for r in results if r["status"]=="ok"]
    pct=100*tot_nonamb/tot_lib if tot_lib else 0
    sils=[r["sil"] for r in ok if r["sil"] is not None]; aris=[r["ari"] for r in ok if r["ari"] is not None]
    print(f"\n=== GATE A1 SUMMARY ===")
    print(f"species with >={MINLIB} libs (labelled): {len(ok)} ; total libs in them: {tot_lib}")
    print(f"non-ambiguous labelled: {tot_nonamb}/{tot_lib} = {pct:.0f}%  (PASS threshold 70%)")
    print(f"mean silhouette: {np.mean(sils):.3f} (thr 0.25) ; mean ARI: {np.mean(aris):.3f} (thr 0.5)")
    verdict="PASS" if (pct>=70 and np.mean(sils)>=0.25 and np.mean(aris)>=0.5) else "FAIL/RESTRICTED"
    print(f"VERDICT: {verdict}")
    json.dump(results, open(f"{OUT}/a1a_tissue_inference.json","w"), indent=1, default=str)
    print(f"wrote {OUT}/a1a_tissue_inference.json")
