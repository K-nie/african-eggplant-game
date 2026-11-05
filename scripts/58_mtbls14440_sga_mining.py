#!/usr/bin/env python3
"""Mine MetaboLights MTBLS14440 (untargeted LC-MS fruit metabolomics; 6 reps each of
S. aethiopicum [G], S. melongena [J], S. undatum [Y]) for GAME-pathway steroidal
glycoalkaloids, matched by accurate-mass adduct m/z (the MAF carries no compound names).

Output: results/metabolomics/MTBLS14440_sga_features.tsv (+ console summary).
Honest scope: fruit only, one S. aethiopicum germplasm, species-level; this does NOT test
the Gilo-vs-Shum organ partition. Annotation is accurate-mass + adduct pattern + aglycone
co-elution (MSI level 2-3), not standard-confirmed.
"""
import csv
from pathlib import Path
from scipy.stats import mannwhitneyu
import statistics as st

ROOT = Path(__file__).resolve().parents[1]
MDIR = ROOT/"data/metabolomics/MTBLS14440"
OUT  = ROOT/"results/metabolomics"; OUT.mkdir(parents=True, exist_ok=True)
G=["G0%d"%i for i in range(1,7)]; J=["J0%d"%i for i in range(1,7)]; Y=["Y0%d"%i for i in range(1,7)]

# diagnostic monoisotopic adduct m/z for the eggplant GAME-pathway SGAs
TARGETS = {
 "positive":[(884.5002,"solasonine","[M+H]+"),(868.5053,"solamargine","[M+H]+"),
             (414.3366,"solasodine (aglycone)","[M+H]+"),
             (1034.553,"alpha-tomatine (tomato control)","[M+H]+")],
 "negative":[(866.4908,"solamargine","[M-H]-"),(912.4963,"solamargine","[M+HCOO]-"),
             (882.4857,"solasonine","[M-H]-")],
}
TOL=0.01  # Da; mains match < 0.001 so this is conservative (~11 ppm at m/z 884)

def vals(r,cols): return [float(r[c]) for c in cols if r.get(c,"") not in("","NA")]

rows_out=[]
for mode in ("positive","negative"):
    maf=MDIR/f"m_MTBLS14440_LC-MS_{mode}_reverse-phase_v2_maf.tsv"
    feats=[(float(r["mass_to_charge"]),r) for r in csv.DictReader(open(maf),delimiter="\t")
           if r.get("mass_to_charge","") not in("","NA")]
    for tm,name,add in TARGETS[mode]:
        cands=sorted([(abs(m-tm),m,r) for m,r in feats if abs(m-tm)<=TOL], key=lambda t:t[0])
        if not cands:
            rows_out.append(dict(compound=name,adduct=add,mode=mode,target_mz=f"{tm:.4f}",
                                 obs_mz="NA",ppm="NA",rt="NA",aeth_mean="NA",mel_mean="NA",und_mean="NA",
                                 fold_aeth_mel="NA",mwu_p_aeth_mel="NA",note="no match within 0.01 Da"))
            continue
        d,m,r=cands[0]
        g,j,yv=vals(r,G),vals(r,J),vals(r,Y)
        gm,jm,ym=st.mean(g),st.mean(j),st.mean(yv)
        fold = gm/jm if jm>0 else float('inf')
        try: p=mannwhitneyu(g,j,alternative="two-sided").pvalue
        except Exception: p=float('nan')
        ppm=(m-tm)/tm*1e6
        rows_out.append(dict(compound=name,adduct=add,mode=mode,target_mz=f"{tm:.4f}",
            obs_mz=f"{m:.4f}",ppm=f"{ppm:+.1f}",rt=str(r.get('retention_time',''))[:7],
            aeth_mean=f"{gm:.4g}",mel_mean=f"{jm:.4g}",und_mean=f"{ym:.4g}",
            fold_aeth_mel=f"{fold:.1f}",mwu_p_aeth_mel=f"{p:.4g}",note="all 6/6 reps detected" if min(len(g),len(j),len(yv))==6 else ""))

cols=["compound","adduct","mode","target_mz","obs_mz","ppm","rt","aeth_mean","mel_mean","und_mean","fold_aeth_mel","mwu_p_aeth_mel","note"]
with open(OUT/"MTBLS14440_sga_features.tsv","w",newline="") as fh:
    w=csv.DictWriter(fh,fieldnames=cols,delimiter="\t"); w.writeheader(); w.writerows(rows_out)

print(f"wrote {OUT/'MTBLS14440_sga_features.tsv'} ({len(rows_out)} target features)")
print(f"{'compound':24s}{'adduct':12s}{'mode':4s} {'ppm':>5} {'aeth':>10} {'mel':>10} {'fold':>6} {'MWU p':>8}")
for r in rows_out:
    print(f"{r['compound']:24s}{r['adduct']:12s}{r['mode'][:3]:4s} {r['ppm']:>5} {r['aeth_mean']:>10} {r['mel_mean']:>10} {r['fold_aeth_mel']:>6} {r['mwu_p_aeth_mel']:>8}")
