"""Summarize repeated simulated histories and sensitivity to cohort composition."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from thresholds import CUTS, GROUPS, write


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter="\t"))


def summarize(folder):
    setups=json.loads((folder/"settings.json").read_text())
    screens=read(folder/"screens.tsv")
    slopes=read(folder/"slopes.tsv")
    grouped={}
    for r in screens:
        key=tuple(r[k] for k in ("arm","method","design","cutoff","group"))
        grouped[key]=r
    estimates,composition=[],[]
    for em in ["true","false"]:
        arms=[k for k,v in setups.items() if v["em"]==em]
        if not arms:
            continue
        for design in ["trios","sibs"]:
            for method in ["hard","soft"]:
                for cut,_ in CUTS:
                    def take(group,key):
                        return sum(float(grouped[(arm,method,design,cut,group)][key]) for arm in arms)
                    retained=np.array([take(g,"kept") for g in GROUPS],int)
                    total=np.array([take(g,"total") for g in GROUPS],int)
                    ss=np.array([take(g,"inferred_ss") for g in GROUPS])
                    base=dict(em=em,runs=len(arms),method=method,design=design,cutoff=cut)
                    item=dict(base,per_group=int(total[0]),single=int(retained[0]),low=int(retained[1]),
                              higher=int(retained[2]),single_nonzero=int(take("single","families_nonzero")),
                              single_over_0_01=int(take("single","families_over_0_01")),
                              single_raw_share=ss[0]/ss.sum())
                    rows=[r for r in slopes if r["arm"] in arms and r["design"]==design
                          and r["method"]==method and r["cutoff"]==cut]
                    for effect in [0,1]:
                        subset=[r for r in rows if float(r["true_beta"])==effect]
                        assert len(subset)==len(arms)
                        def get(key):
                            return np.array([float(r[key]) for r in subset])
                        prediction=get("expected_beta")
                        item[f"beta{effect}_expected"]=prediction.mean()
                        item[f"beta{effect}_sd"]=np.sqrt(get("variance").mean()+prediction.var())
                        item[f"beta{effect}_oracle_sd"]=np.sqrt(get("oracle_variance").mean())
                        item[f"beta{effect}_paired_rmse"]=np.sqrt(np.mean(get("paired_delta_sd")**2+(prediction-effect)**2))
                    item.update(beta1_min=prediction.min(),beta1_max=prediction.max(),
                                oracle_info_retained=get("oracle_information_retained").mean(),
                                residual_single_ss_share=get("residual_single_ss_share").mean())
                    estimates.append(item)
                    for pure in (1/3,.90,.99):
                        for low_share in (.5,1.):
                            weights=np.array([pure,(1-pure)*low_share,(1-pure)*(1-low_share)])/total
                            kept=weights*retained
                            den=weights*ss
                            composition.append(dict(base,proportion_single=pure,
                                low_fraction_among_admixed=low_share,retained_share=kept.sum(),
                                fraction_single_among_retained=kept[0]/kept.sum() if kept.sum() else "NA",
                                single_raw_ss_share=den[0]/den.sum() if den.sum() else "NA"))
    write(folder/"pooled.tsv",estimates)
    write(folder/"composition.tsv",composition)


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out",type=Path,required=True)
    summarize(ap.parse_args().out)
