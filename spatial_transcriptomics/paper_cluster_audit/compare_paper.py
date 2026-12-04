#!/usr/bin/env python3
"""Compare author-style sensitivity branches and interrogate original marker counts."""
import argparse
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csc_matrix


COHORTS = ("GSE352523","GSE241870")
SMC = ["MYH11","CNN1","CARMN","ELN"]
FIBRO = ["CCDC80","PODN","SERPINF1","LUM","PI16"]
MYELOID = ["MS4A7","FCER1G","CD68"]
ENDO = ["PECAM1","VWF","ROBO4"]
SMC_STATES = {"SMC2":["PLN","LGR6"], "SMC3":["NR4A3","ADAMTS4","DACT1"],
              "SMC4":["CARTPT","TNFRSF11B","CYTL1"], "SMC5":["HAS1"]}
VISIUM = ["ACTA2","TAGLN","MYL9","CNN1","DCN","LUM","COL1A1","COL1A2","COL3A1",
          "PECAM1","VWF","CLDN5","ITGAV","ITGB3","ITGB5","C1QA","C1QC","CD163","IGKC",
          "ADIPOQ","PLIN1","HBA1","HBA2","SOX10","PLP1","S100B","CARTPT"]


def table(path):
    return pd.read_csv(path,sep="\t")


def save(frame, path):
    pd.DataFrame(frame).to_csv(path,sep="\t",index=False,na_rep="")


def gene_counts(path, genes):
    with h5py.File(path) as f:
        names = pd.Index(f["genes"].asstr()[:])
        ids = pd.Index(f["unit_ids"].asstr()[:],name="unit_id")
        keep = [g for g in genes if g in names]
        matrix = csc_matrix((f["data"][:],f["indices"][:],f["indptr"][:]),shape=(len(names),len(ids)))
        return pd.DataFrame(matrix[names.get_indexer(keep)].toarray().T,index=ids,columns=keep)


def ari(counts):
    def pairs(x):
        return np.asarray(x,dtype=float)*(np.asarray(x,dtype=float)-1)/2
    total = pairs(counts.sum())
    vertical = pairs(counts.sum(axis=0)).sum()
    horizontal = pairs(counts.sum(axis=1)).sum()
    expected = vertical*horizontal/total
    maximum = (vertical+horizontal)/2
    return float((pairs(counts).sum()-expected)/(maximum-expected))


def expression_stats(labels, gene_raw, totals, cluster_name):
    raw = gene_raw.loc[labels.index]
    normalized = raw.div(totals.loc[labels.index],axis=0)*10000
    rows=[]
    for c in sorted(labels.unique()):
        inside = labels.eq(c)
        mean = normalized.loc[inside].mean()
        other = normalized.loc[~inside].mean()
        logfc = np.log2((mean+.1)/(other+.1))
        pct = raw.loc[inside].gt(0).mean()
        pct_out = raw.loc[~inside].gt(0).mean()
        for gene in raw:
            rows.append({cluster_name:c,"n_units":int(inside.sum()),"gene":gene,
                         "detection_fraction":pct[gene],"rest_detection_fraction":pct_out[gene],
                         "log2fc_normalized_mean_vs_rest":logfc[gene]})
    return rows


def merscope_codetection(old, raw, target):
    panel = old.join(raw,how="inner",validate="one_to_one")
    which = {
        "SMC_ge2":panel[SMC].gt(0).sum(axis=1).ge(2),
        "fibro_ge2":panel[FIBRO].gt(0).sum(axis=1).ge(2),
        "SMC3_ge2":panel[SMC_STATES["SMC3"]].gt(0).sum(axis=1).ge(2),
        "SMC4_CARTPT_and_TNFRSF11B":panel.CARTPT.gt(0)&panel.TNFRSF11B.gt(0),
        "CARTPT":panel.CARTPT.gt(0),
        "TNFRSF11B":panel.TNFRSF11B.gt(0),
        "CYTL1":panel.CYTL1.gt(0),
        "myeloid_ge1":panel[MYELOID[:2]].gt(0).any(axis=1),
        "myeloid_both":panel[MYELOID[:2]].gt(0).all(axis=1),
        "PECAM1":panel.PECAM1.gt(0),
        "endothelial_ge2":panel[ENDO].gt(0).sum(axis=1).ge(2),
        "endothelial_core_VWF_or_ROBO4":panel[["VWF","ROBO4"]].gt(0).any(axis=1),
    }
    which["SMC_ge2_and_fibro_ge2"] = which["SMC_ge2"]&which["fibro_ge2"]
    which["myeloid_ge1_and_PECAM1"] = which["myeloid_ge1"]&which["PECAM1"]
    which["myeloid_ge1_and_endothelial_ge2"] = which["myeloid_ge1"]&which["endothelial_ge2"]
    which["myeloid_ge1_and_endothelial_VWF_or_ROBO4"] = which["myeloid_ge1"]&which["endothelial_core_VWF_or_ROBO4"]
    attach = panel[["cluster_primary","donor_id"]].join(pd.DataFrame(which))
    rows=[]
    for by,groups in [("cluster",["cluster_primary"]),("cluster_and_donor",["cluster_primary","donor_id"])]:
        for key, chunk in attach.groupby(groups,sort=True):
            for name in which:
                rows.append(dict(scope=by,cluster=key[0],donor_id=key[1] if len(key)>1 else "",
                                 pattern=name,n_units=len(chunk),n_detected=int(chunk[name].sum()),
                                 fraction=chunk[name].mean()))
    save(rows,target/"merscope_codetection.tsv")


def compare(root, target, only_markers=False):
    overall = []
    for dataset in COHORTS:
        work = target/dataset
        work.mkdir(exist_ok=True)
        previous = table(root/dataset/"units_annotated.tsv.gz").set_index("unit_id",verify_integrity=True)
        targeted = dataset=="GSE241870"
        h5 = target/"merscope_paper_counts.h5" if targeted else root/"input"/dataset/"counts_csc.h5"
        genes = list(dict.fromkeys(SMC+FIBRO+MYELOID+ENDO+sum(SMC_STATES.values(),[]))) if targeted else VISIUM
        raw = gene_counts(h5,genes)
        if not previous.index.isin(raw.index).all():
            raise ValueError(f"{dataset}: previous QC identifiers absent from paper input")
        save(expression_stats(previous.cluster_primary,raw,previous.total_counts,"cluster"),
             work/"original_cluster_paper_markers.tsv")
        if targeted:
            merscope_codetection(previous,raw,work)
            primary_mural = previous["major_group"].eq("VSMC / mural")
            mixed_candidate = previous.cluster_primary.eq("C06")
            comparison = previous.loc[primary_mural | mixed_candidate]
            save(expression_stats(comparison.cluster_primary,raw,comparison.total_counts,"cluster"),
                 work/"merscope_within_mural_marker_stats.tsv")
        else:
            m011 = previous.loc[previous.donor_id.eq("M011") & previous.cluster_primary.isin(["C00","C07"])]
            save(expression_stats(m011.cluster_primary,raw,m011.total_counts,"cluster"),
                 work/"M011_C00_C07_marker_contrast.tsv")
        if only_markers:
            continue
        details, old_to_new, new_to_old, marker_stat = [],[],[],[]
        for source in sorted(work.glob("*/paper_style_assignments.tsv.gz")):
            alt = table(source).set_index("unit_id",verify_integrity=True)
            for resolution in alt.filter(regex="^louvain"):
                name = f"{source.parent.name}_{resolution.removeprefix('louvain_')}"
                both = previous[["cluster_primary","major_group","donor_id","sample_id"]].join(
                    alt[[resolution]].rename(columns={resolution:"paper_cluster"}),how="inner",validate="one_to_one")
                cross = pd.crosstab(both.cluster_primary,both.paper_cluster)
                stratum = pd.crosstab(alt[resolution],alt.donor_id)
                max_frac = stratum.max(axis=1)/stratum.sum(axis=1)
                overall.append(dict(dataset_id=dataset,variant=name,n_previous=len(previous),
                                    n_paper_style=len(alt),n_shared=len(both),n_clusters=alt[resolution].nunique(),
                                    cluster_ari_common_units=ari(cross.to_numpy()),
                                    clusters_ge_80pct_one_donor=int(max_frac.ge(.8).sum())))
                full_totals = alt.total_counts
                info = expression_stats(alt[resolution],raw,full_totals,"paper_cluster")
                marker_stat.extend({"variant":name,**record} for record in info)
                for old, row in cross.iterrows():
                    original_n = int(row.sum())
                    best = row.idxmax()
                    best_overlap = int(row.loc[best])
                    old_to_new.append(dict(variant=name,cluster=old,n_original_shared=original_n,
                                           best_paper_cluster=best,n_match=best_overlap,
                                           retained_fraction=best_overlap/original_n,
                                           reciprocal_fraction=best_overlap/cross[best].sum(),
                                           n_new_clusters_with_10pct_original=int(row.ge(.10*original_n).sum())))
                for new, g in both.groupby("paper_cluster",sort=True):
                    lineage = g.major_group.value_counts()
                    new_to_old.append(dict(variant=name,paper_cluster=new,n_paper_all=int(stratum.loc[new].sum()),
                                           n_shared=len(g),major_group_overlap=lineage.index[0],
                                           major_group_fraction=lineage.iloc[0]/len(g),
                                           composition="; ".join(f"{k} {v/len(g):.1%}" for k,v in lineage.items()),
                                           max_donor=stratum.loc[new].idxmax(),max_donor_fraction=max_frac.loc[new]))
                for (sample, original, new), count in both.value_counts(["sample_id","cluster_primary","paper_cluster"]).items():
                    details.append(dict(variant=name,sample_id=sample,cluster=original,paper_cluster=new,n_units=count))
        save(old_to_new,work/"original_to_paper_style_clusters.tsv")
        save(new_to_old,work/"paper_style_cluster_composition.tsv")
        save(marker_stat,work/"paper_style_cluster_markers.tsv")
        save(details,work/"crosswalk_by_section.tsv")
    if not only_markers:
        save(overall,target/"method_comparison.tsv")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("standardized",type=Path)
    parser.add_argument("audit",type=Path)
    parser.add_argument("--only-markers",action="store_true")
    a=parser.parse_args()
    compare(a.standardized,a.audit,a.only_markers)


if __name__=="__main__":
    main()
