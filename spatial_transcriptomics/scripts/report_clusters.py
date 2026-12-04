#!/usr/bin/env python3
"""Compare expression-derived aortic clusters to the existing atlas mapping."""

import argparse
import io
from pathlib import Path
import tarfile

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from PIL import Image
from scipy.sparse import csc_matrix
from scipy.spatial import cKDTree

from prepare_counts import COHORTS, member


GROUP_COLORS = {
    "VSMC / mural": "#CC6EA4", "Pericyte-like": "#8C549C", "Fibroblast / ECM": "#476D87",
    "Endothelial": "#7A992B", "Fibrovascular": "#0F8684", "Myeloid": "#53A85F",
    "Immune-rich mixed": "#E2AE65", "Lymphoid": "#4797C1", "Mast": "#23452F",
    "Adipose / stromal": "#AC7965", "Neural-like": "#AB3282",
    "Mixed / unresolved": "#9197A4", "Blood / erythroid": "#B24652",
}
KEY_MARKERS = {
    "GSE352523": ["ACTA2", "TAGLN", "MYL9", "RGS5", "PDGFRB", "DCN", "LUM", "COL1A2", "PI16",
                  "VWF", "PECAM1", "CLDN5", "C1QA", "CD163", "MS4A7", "PTPRC",
                  "CD3D", "NKG7", "MS4A1", "TPSAB1", "ADIPOQ", "PPARG"],
    "GSE241870": ["MYH11", "CARMN", "CNN1", "CARTPT", "RGS5", "LUM", "PODN", "CCDC80", "SERPINF1",
                  "VWF", "PECAM1", "MS4A7", "FCER1G", "C1QA", "CD68", "PTPRC", "CD3D", "NKG7",
                  "MS4A1", "KIT", "TPSAB1"],
}
DONOR_MARKERS = {
    "GSE352523": {"VSMC / mural": ["ACTA2","TAGLN","MYL9"],
                  "Fibroblast / ECM": ["DCN","LUM","SERPINF1"],
                  "Fibrovascular": ["DCN","LUM","VWF","PECAM1","CLDN5"],
                  "Immune-rich mixed": ["C1QA","C1QC","IGKC","SPP1"]},
    "GSE241870": {"VSMC / mural": ["MYH11","CARMN","CNN1"],
                  "Fibroblast / ECM": ["CCDC80","PODN","SERPINF1","LUM"],
                  "Endothelial": ["VWF","PECAM1","ROBO4"],
                  "Myeloid": ["MS4A7","FCER1G","PECAM1"],
                  "Mixed / unresolved": ["NOTCH3","PDGFRB","LUM","PODN"]},
}


def read(path):
    return pd.read_csv(path, sep="\t")


def save(frame, path):
    frame.to_csv(path, index=False, sep="\t", na_rep="")


def summarize_evidence(root, target, cohort, units):
    weights = []
    labels = []
    for sample, group in units.groupby("sample_id", sort=False):
        original = read(root / "standardized" / cohort / sample / "units.tsv.gz").set_index("barcode", verify_integrity=True)
        fit = read(root / "results" / cohort / sample / "celltype_weights.tsv.gz").set_index("barcode", verify_integrity=True)
        ids = group.barcode.astype(str)
        check = original.loc[ids]
        if len(ids) != len(set(ids)) or not check.qc_pass.all():
            raise ValueError(f"{sample}: QC or barcode discrepancy with atlas mapping")
        if list(ids) != list(fit.loc[ids].index):
            raise ValueError(f"{sample}: could not join mapping weights")
        index = group.unit_id.to_numpy()
        weights.append(fit.loc[ids].set_axis(index))
        labels.append(check.label.set_axis(index))
    reference = pd.concat(weights, verify_integrity=True).loc[units.unit_id]
    old_label = pd.concat(labels, verify_integrity=True).loc[units.unit_id]
    units = units.assign(atlas_label=old_label.to_numpy())
    map_units = units.set_index("unit_id")[["cluster_primary", "sample_id", "donor_id"]].join(reference, validate="one_to_one")
    summaries = []
    for cluster, group in units.groupby("cluster_primary", sort=True):
        n = len(group)
        donor = group.donor_id.value_counts()
        label = group.atlas_label.value_counts()
        summaries.append(dict(cluster=cluster, n_units=n, n_donors=int(donor.size),
                              n_donors_with_20_units=int(donor.ge(20).sum()),
                              n_sections=group.sample_id.nunique(), max_donor=donor.index[0],
                              max_donor_fraction=donor.iloc[0]/n,
                              median_counts=float(group.total_counts.median()),
                              median_genes=float(group.detected_genes.median()),
                              top_atlas_labels="; ".join(f"{k} {v/n:.1%}" for k,v in label.head(4).items())))
    basic = pd.DataFrame(summaries)
    avg = map_units.groupby("cluster_primary")[reference.columns.tolist()].mean().reset_index(names="cluster")
    evidence = basic.merge(avg, on="cluster", validate="one_to_one")
    save(evidence, target / "cluster_reference_evidence.tsv")
    atlas_cross = units.value_counts(["cluster_primary", "atlas_label"]).rename("n_units").reset_index()
    atlas_cross["fraction_within_cluster"] = atlas_cross.n_units / atlas_cross.groupby("cluster_primary").n_units.transform("sum")
    save(atlas_cross, target / "atlas_label_crosswalk.tsv")
    return units, evidence


def fractions(units):
    fields = ["sample_id", "donor_id", "disease", "subgroup"]
    groups = sorted(units.major_group.unique())
    section = units[fields].drop_duplicates().merge(pd.DataFrame({"major_group":groups}), how="cross")
    observed = units.value_counts(fields+["major_group"]).rename("n_group").reset_index()
    section = section.merge(observed, how="left", on=fields+["major_group"], validate="one_to_one").fillna({"n_group":0})
    section["n_group"] = section.n_group.astype(int)
    section["n_qc"] = section.groupby("sample_id").n_group.transform("sum")
    section["section_fraction"] = section.n_group / section.n_qc
    donor = section.groupby(fields[1:]+["major_group"], as_index=False).agg(
        n_sections=("sample_id","nunique"), n_group=("n_group","sum"), n_qc=("n_qc","sum"),
        mean_section_fraction=("section_fraction","mean"), min_section_fraction=("section_fraction","min"),
        max_section_fraction=("section_fraction","max"))
    donor["pooled_within_donor_fraction"] = donor.n_group / donor.n_qc
    return section, donor


def donor_marker_check(path, units, cohort):
    genes_needed = set(sum(DONOR_MARKERS[cohort].values(), []))
    with h5py.File(path) as f:
        ids = pd.Index(f["unit_ids"].asstr()[:])
        genes = pd.Index(f["genes"].asstr()[:])
        keys = genes[genes.isin(genes_needed)]
        counts = csc_matrix((f["data"][:],f["indices"][:],f["indptr"][:]),shape=(len(genes),len(ids)))
        measured = counts[genes.get_indexer(keys)].toarray()
    loc = ids.get_indexer(units.unit_id)
    if (loc<0).any() or not ids.is_unique:
        raise ValueError(f"{cohort}: marker matrix does not match clustered units")
    raw = pd.DataFrame(measured[:,loc].T,columns=keys,index=units.index)
    norm = raw.div(units.total_counts,axis=0)*10000
    stats = []
    for donor, rows in units.groupby("donor_id",sort=False):
        for label, genes in DONOR_MARKERS[cohort].items():
            inside = rows.major_group.eq(label)
            n, n_rest = int(inside.sum()),int((~inside).sum())
            idx,other = rows.index[inside],rows.index[~inside]
            for gene in genes:
                row = dict(donor_id=donor,disease=rows.disease.iloc[0],subgroup=rows.subgroup.iloc[0],
                           major_group=label,marker=gene,n_group=n,n_rest=n_rest,panel_covered=gene in raw,
                           descriptive_evaluable=(n>=20 and n_rest>=20 and gene in raw))
                if gene in raw and n and n_rest:
                    a,b = raw.loc[idx,gene],raw.loc[other,gene]
                    p,q = norm.loc[idx,gene].mean(),norm.loc[other,gene].mean()
                    row.update(pct_detected=float(a.gt(0).mean()),pct_detected_rest=float(b.gt(0).mean()),
                               log2fc_vs_same_donor_rest=float(np.log2((p+.1)/(q+.1))))
                stats.append(row)
    return pd.DataFrame(stats)


def spatial_check(units, cohort):
    rows = []
    platform = "spots" if cohort == "GSE352523" else "segmented cells"
    for sample, g in units.groupby("sample_id", sort=False):
        xy = g[["x","y"]].to_numpy()
        tree = cKDTree(xy)
        if platform == "spots":
            pitch = float(np.median(tree.query(xy,k=2)[0][:,1]))
            edge = tree.query_pairs(pitch*1.14, output_type="ndarray")
            distance_rule = f"within 1.14 x median spot pitch ({pitch:.3f} hires px)"
        else:
            _, neighbor = tree.query(xy,k=7,distance_upper_bound=100)
            i = np.repeat(np.arange(len(g)),6)
            j = neighbor[:,1:].ravel()
            valid = (j<len(g)) & (i!=j)
            edge = np.unique(np.sort(np.column_stack((i[valid],j[valid])),axis=1),axis=0)
            distance_rule = "up to 6 nearest other cell centers within 100 um"
        for label in ["cluster_primary","major_group"]:
            class_ids = g[label].to_numpy()
            sizes = g[label].value_counts().to_numpy()
            observed = np.mean(class_ids[edge[:,0]]==class_ids[edge[:,1]])
            expected = np.sum(sizes*(sizes-1))/(len(g)*(len(g)-1))
            rows.append(dict(sample_id=sample, donor_id=g.donor_id.iloc[0], unit=platform, label_level=label,
                             n_units=len(g), n_edges=len(edge), same_label_fraction=observed,
                             random_label_fraction=expected,
                             observed_over_expected=observed/expected,
                             adjacency_definition=distance_rule))
    return pd.DataFrame(rows)


def cluster_colors(ordered):
    palette = [*plt.get_cmap("tab20").colors, *plt.get_cmap("tab20b").colors, *plt.get_cmap("tab20c").colors]
    if len(ordered)>len(palette):
        raise ValueError("Too many clusters for plot palette")
    return dict(zip(ordered,palette))


def palette_key(ax, labels, colors, ncol=3, y=-.03):
    handles = [Line2D([0],[0], linestyle="none", marker="o", color=colors[k],
                      markersize=5, label=k) for k in labels]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(.5,y), ncol=ncol,
              frameon=False, fontsize=8, columnspacing=1)


def draw_embedding(ax, units, label, title, labels, colors, ncol):
    shuffled = units.sample(frac=1,random_state=131)
    ax.scatter(shuffled.UMAP1,shuffled.UMAP2,s=2.3,c=shuffled[label].map(colors).tolist(),
               linewidths=0,alpha=.78,rasterized=True)
    ax.set_title(title, loc="left", fontsize=12)
    ax.set(xlabel="UMAP 1",ylabel="UMAP 2",xticks=[],yticks=[])
    ax.spines[["top","right"]].set_visible(False)
    palette_key(ax,labels,colors,ncol,y=-.085)


def export(fig, target, name):
    fig.savefig(target / f"{name}.pdf", dpi=250)
    fig.savefig(target / f"{name}.png", dpi=210)
    plt.close(fig)


def overview(target, cohort, units, markers, evidence):
    caption = "Visium transcriptomic spot programs" if cohort=="GSE352523" else "MERSCOPE segmented-cell groups"
    labels = sorted(units.major_group.unique())
    group_palette = {k:GROUP_COLORS[k] for k in labels}
    clusters = sorted(units.cluster_primary.unique())
    donors = sorted(units.donor_id.unique())
    fig,axes = plt.subplots(1,3,figsize=(14,6),layout="constrained")
    fig.suptitle(f"{cohort}  |  {caption}  |  {len(units):,} QC-passing units",fontsize=16,weight="bold")
    draw_embedding(axes[0],units,"cluster_primary","a  Unsupervised Leiden",clusters,cluster_colors(clusters),5)
    draw_embedding(axes[1],units,"major_group","b  Marker-supported labels",labels,group_palette,2)
    draw_embedding(axes[2],units,"donor_id","c  Source donors",donors,cluster_colors(donors),3)
    export(fig,target,"cohort_overview")

    keys = [g for g in KEY_MARKERS[cohort] if g in set(markers.gene)]
    chart = markers[markers.gene.isin(keys)].merge(evidence[["cluster","major_group"]],on="cluster",validate="many_to_one")
    chart["row"] = chart.cluster + "  " + chart.major_group + "  (n=" + chart.n_units.map("{:,}".format) + ")"
    means = chart.pivot(index="row",columns="gene",values="mean_log1p").reindex(columns=keys)
    group_sizes = chart.drop_duplicates("row").set_index("row").n_units.reindex(means.index)
    baseline = means.loc[group_sizes.ge(20)]
    scaled = ((means-baseline.mean())/baseline.std().replace(0,1)).clip(-2,2)
    detected = chart.pivot(index="row",columns="gene",values="pct_detected").reindex(index=means.index,columns=keys)
    fig,ax = plt.subplots(figsize=(max(11,len(keys)*.55),max(5,len(means)*.38+2)),layout="constrained")
    xx,yy = np.meshgrid(np.arange(len(keys)),np.arange(len(means)))
    im = ax.scatter(xx.ravel(),yy.ravel(),s=150*detected.to_numpy().ravel(),c=scaled.to_numpy().ravel(),
                    cmap="RdBu_r",vmin=-2,vmax=2,edgecolors="none")
    ax.set(xticks=np.arange(len(keys)),yticks=np.arange(len(means)),yticklabels=means.index,
           ylim=(len(means)-.5,-.5),xlim=(-.6,len(keys)-.4))
    ax.set_xticklabels(keys,rotation=55,ha="right")
    ax.set_title(f"{cohort}  |  Marker detection by Leiden cluster",loc="left",fontsize=15,weight="bold")
    fig.colorbar(im,ax=ax,shrink=.65,label="Gene-wise z score of cluster mean log expression")
    size = [Line2D([0],[0],linestyle="none",marker="o",color="#333333",markersize=np.sqrt(150*p),label=f"{p:.0%}")
            for p in [.10,.30,.60,.90]]
    ax.legend(handles=size,title="Detected units",loc="upper left",bbox_to_anchor=(1.015,.22),
              frameon=False,fontsize=8,labelspacing=.65)
    ax.spines[:].set_visible(False)
    export(fig,target,"cluster_marker_dotplot")


def section_fig(root,target,cohort,units):
    palette = cluster_colors(sorted(units.cluster_primary.unique()))
    ref = {"GSE352523":"GSM10157797","GSE241870":"GSM7744732"}[cohort]
    with PdfPages(target/"all_section_spatial_maps.pdf") as pdf, tarfile.open(root/"raw"/cohort/f"{cohort}_RAW.tar") as archive:
        files = archive.getnames()
        for sample, group in units.groupby("sample_id",sort=False):
            visium = cohort=="GSE352523"
            background = None
            if visium:
                original = member(archive,files,sample,"_tissue_hires_image.png.gz")
                original = Image.open(io.BytesIO(original)).convert("RGB")
                width, height = original.size
                original.thumbnail((1100,1100),Image.Resampling.LANCZOS)
                background = np.asarray(original)
            fig,axes = plt.subplots(1,3,figsize=(13,5.1),layout="constrained")
            fig.suptitle(f"{sample}  |  {group.donor_id.iloc[0]}  |  {group.subgroup.iloc[0]}  |  {len(group):,} QC units",
                         fontsize=14,weight="bold")
            x,y = group.x,group.y
            margin = (max(x.max()-x.min(),y.max()-y.min()))*.04
            for ax in axes:
                ax.set(xlim=(x.min()-margin,x.max()+margin),ylim=(y.max()+margin,y.min()-margin),aspect="equal")
                ax.axis("off")
            for i,(field,title,colors) in enumerate([
                (None,"a  GEO H&E" if visium else "a  Segmented cell footprint",None),
                ("cluster_primary","b  Unsupervised Leiden",palette),
                ("major_group","c  Marker-supported labels",GROUP_COLORS),
            ]):
                ax = axes[i]
                ax.set_title(title,loc="left",fontsize=11)
                if background is not None:
                    ax.imshow(background,extent=(-.5,width-.5,height-.5,-.5),interpolation="bilinear",
                              alpha=1 if field is None else .37,rasterized=True)
                if field is None:
                    if not visium:
                        ax.scatter(x,y,c="#777F8B",s=.8,linewidths=0,rasterized=True)
                    continue
                order = sorted(group[field].unique())
                ax.scatter(x,y,c=group[field].map(colors).tolist(),s=4.2 if visium else 1.6,
                           linewidths=0,alpha=.92,rasterized=True)
                palette_key(ax,order,colors,ncol=4 if i==1 else 2)
            pdf.savefig(fig,dpi=200)
            if sample == ref:
                fig.savefig(target/"representative_section.png",dpi=210)
            plt.close(fig)


def report(root, out, cohort, annotations):
    target = out / cohort
    units = read(target / "units_clustered.tsv.gz")
    if units.unit_id.duplicated().any():
        raise ValueError("Duplicate analysis units")
    units,evidence = summarize_evidence(root,target,cohort,units)
    if annotations is None:
        return
    definitions = read(annotations).query("dataset_id == @cohort").drop(columns="dataset_id")
    if set(definitions.cluster)!=set(evidence.cluster) or definitions.cluster.duplicated().any():
        raise ValueError(f"{cohort}: annotations do not cover clusters exactly")
    if not set(definitions.major_group).issubset(GROUP_COLORS):
        raise ValueError(f"{cohort}: annotation palette missing a group")
    evidence = definitions.merge(evidence,on="cluster",validate="one_to_one")
    units = units.merge(definitions[["cluster","major_group","program"]],left_on="cluster_primary",
                        right_on="cluster",validate="many_to_one").drop(columns="cluster")
    save(evidence,target/"cluster_annotations_and_evidence.tsv")
    section,donor = fractions(units)
    save(section,target/"group_fraction_by_section.tsv")
    save(donor,target/"group_fraction_by_donor.tsv")
    marker_evidence = donor_marker_check(out/"input"/cohort/"counts_csc.h5", units, cohort)
    save(marker_evidence,target/"marker_evidence_by_donor.tsv")
    save(spatial_check(units,cohort),target/"spatial_neighbor_concordance.tsv")
    save(units,target/"units_annotated.tsv.gz")
    summary = units.groupby("major_group",as_index=False).agg(
        n_units=("unit_id","size"), n_donors_any=("donor_id","nunique"), n_sections_any=("sample_id","nunique"))
    summary["fraction_all_qc_units"] = summary.n_units / len(units)
    count_support = donor.assign(supported=donor.n_group.ge(20)).groupby("major_group").supported.sum()
    summary["n_donors_with_20_units"] = summary.major_group.map(count_support)
    save(summary.sort_values("n_units",ascending=False),target/"major_group_summary.tsv")
    overview(target,cohort,units,read(target/"lineage_marker_statistics.tsv"),evidence)
    section_fig(root,target,cohort,units)
    print(f"{cohort}: {len(evidence)} clusters, {len(summary)} report groups, {units.sample_id.nunique()} spatial maps",flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("--cohorts",nargs="+",choices=COHORTS,default=COHORTS)
    parser.add_argument("--annotations",type=Path)
    args = parser.parse_args()
    plt.rcParams.update({"font.family":["DejaVu Sans","sans-serif"],"pdf.fonttype":42,
                         "font.size":9,"figure.facecolor":"white"})
    for cohort in args.cohorts:
        report(args.root,args.out,cohort,args.annotations)


if __name__=="__main__":
    main()
