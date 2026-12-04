#!/usr/bin/env Rscript
# Summaries that test the atlas against the spatial data (independent of the atlas):
#  1. MERSCOPE: RCTD L1 type per cell vs the de novo MERSCOPE lineages (paper_cluster_audit_v2)
#  2. Visium:   mean RCTD weight of each atlas label in each RPCA cluster; media (R02,R03,R08) vs
#               adventitia (R01,R04,R05,R06,R07,R10) enrichment, per donor
#  3. Disease direction: atlas label share (Normal vs TAA donors) vs spatial share (HC vs TAA)
# Usage: Rscript 03_summarise_validation.R <spatial_aorta root> <asv1 dir>
args <- commandArgs(trailingOnly = TRUE)
top <- args[[1]]; asv <- args[[2]]
suppressPackageStartupMessages(library(data.table))
sr <- file.path(top, "standardized_reanalysis")
out <- file.path(asv, "results"); dir.create(out, showWarnings = FALSE)
rd <- function(f) fread(cmd = if (grepl("gz$", f)) paste("gzip -dc", shQuote(f)) else paste("cat", shQuote(f)))
have <- function(d) file.exists(file.path(asv, "rctd", d, "weights_full.tsv.gz"))

## 1. MERSCOPE agreement ------------------------------------------------------------
for (lev in c("L1", "L2")) {
  d <- paste0("merscope_", lev); if (!have(d)) next
  res <- rd(file.path(asv, "rctd", d, "results_doublet.tsv.gz"))
  mer <- rd(file.path(sr, "GSE241870/units_annotated.tsv.gz"))
  lin <- c("VSMC / mural" = "SMC", "Fibroblast / ECM" = "Fibroblast", "Myeloid" = "Myeloid",
           "Endothelial" = "Endothelial", "Mixed / unresolved" = "Transitional mural-fibroblast")
  mer[, lineage := lin[major_group]]
  mer[cluster_primary == "C11", lineage := NA]
  m <- merge(mer[!is.na(lineage), .(unit_id, donor_id, lineage)], res[, .(unit_id, spot_class, first_type, second_type)],
             by = "unit_id", all.x = TRUE)
  m[is.na(spot_class) | spot_class == "reject", first_type := "Not assigned (RCTD reject / filtered)"]
  ct <- m[, .N, by = .(lineage, atlas_type = first_type)][, pct := 100 * N / sum(N), by = lineage]
  fwrite(ct[order(lineage, -N)], file.path(out, paste0("merscope_", lev, "_vs_denovo_lineage.tsv")), sep = "\t")
  fwrite(m, file.path(out, paste0("merscope_", lev, "_cell_assignments.tsv.gz")), sep = "\t")
}

## 2. Visium: weights by RPCA cluster and media/adventitia ----------------------------
vis <- rd(file.path(sr, "paper_cluster_audit_v2/visium_rpca_integrated/rpca_assignments.tsv.gz"))
media <- c("R02", "R03", "R08"); advent <- c("R01", "R04", "R05", "R06", "R07", "R10")
for (lev in c("L1", "L2")) {
  d <- paste0("visium_", lev); if (!have(d)) next
  w <- rd(file.path(asv, "rctd", d, "weights_full.tsv.gz"))
  x <- merge(vis[, .(unit_id, donor_id, sample_id, rpca_cluster)], w, by = "unit_id")
  long <- melt(x, id.vars = c("unit_id", "donor_id", "sample_id", "rpca_cluster"), variable.name = "label", value.name = "w")
  fwrite(dcast(long[, .(w = mean(w)), by = .(rpca_cluster, label)], rpca_cluster ~ label, value.var = "w"),
         file.path(out, paste0("visium_", lev, "_mean_weight_by_cluster.tsv")), sep = "\t")
  long[, layer := fifelse(rpca_cluster %in% media, "media", fifelse(rpca_cluster %in% advent, "adventitia", "low-depth"))]
  lay <- long[layer != "low-depth", .(w = mean(w)), by = .(donor_id, label, layer)]
  lay <- dcast(lay, donor_id + label ~ layer, value.var = "w")
  lay[, log2_adv_vs_media := log2((adventitia + 1e-3) / (media + 1e-3))]
  summ <- lay[, .(donors = sum(!is.na(log2_adv_vs_media)), median_log2_adv_vs_media = median(log2_adv_vs_media, na.rm = TRUE),
                  donors_adventitia_higher = sum(log2_adv_vs_media > 0, na.rm = TRUE),
                  mean_w_media = mean(media, na.rm = TRUE), mean_w_adventitia = mean(adventitia, na.rm = TRUE)), by = label]
  fwrite(lay, file.path(out, paste0("visium_", lev, "_layer_by_donor.tsv")), sep = "\t")
  fwrite(summ[order(median_log2_adv_vs_media)], file.path(out, paste0("visium_", lev, "_layer_summary.tsv")), sep = "\t")
}

## 3. Disease direction (descriptive) --------------------------------------------------
am <- rd(file.path(asv, "reference/atlas_cell_meta.tsv.gz"))
lv <- rd(file.path(asv, "reference/label_levels.tsv"))
am <- merge(am[, .(cell, donor_uid, group1, celltype_refined)], unique(lv[, .(celltype_refined, L2)]), by = "celltype_refined")
am <- am[group1 %in% c("Normal aorta", "Thoracic aortic aneurysm") & !is.na(L2)]
sh <- am[, .N, by = .(donor_uid, group1, L2)][, share := N / sum(N), by = donor_uid]
sh <- dcast(sh, donor_uid + group1 ~ L2, value.var = "share", fill = 0)
sh <- melt(sh, id.vars = c("donor_uid", "group1"), variable.name = "label", value.name = "share")
atl <- sh[, .(atlas_median_share = median(share)), by = .(label, group1)]
atl <- dcast(atl, label ~ group1, value.var = "atlas_median_share")
setnames(atl, c("Normal aorta", "Thoracic aortic aneurysm"), c("atlas_normal", "atlas_TAA"))
if (have("visium_L2")) {
  w <- rd(file.path(asv, "rctd", "visium_L2", "weights_full.tsv.gz"))
  meta_v <- rd(file.path(sr, "paper_cluster_audit_v2/metadata/GSE352523_sample_metadata_v2.tsv"))
  x <- merge(vis[, .(unit_id, sample_id, donor_id)], w, by = "unit_id")
  x <- merge(x, meta_v[, .(sample_id, group_paper)], by = "sample_id")
  long <- melt(x, id.vars = c("unit_id", "sample_id", "donor_id", "group_paper"), variable.name = "label", value.name = "w")
  dv <- long[, .(share = mean(w)), by = .(donor_id, group_paper, label)]
  dv[, grp := fifelse(group_paper == "HC", "spatial_HC", "spatial_TAA")]
  sp <- dcast(dv[, .(m = median(share)), by = .(label, grp)], label ~ grp, value.var = "m")
  dd <- merge(atl, sp, by = "label", all = TRUE)
  dd[, `:=`(atlas_log2_TAA_vs_normal = log2((atlas_TAA + 1e-3) / (atlas_normal + 1e-3)),
            spatial_log2_TAA_vs_HC = log2((spatial_TAA + 1e-3) / (spatial_HC + 1e-3)))]
  dd[, same_direction := sign(atlas_log2_TAA_vs_normal) == sign(spatial_log2_TAA_vs_HC)]
  fwrite(dd, file.path(out, "disease_direction_atlas_vs_visium_L2.tsv"), sep = "\t")
}
message("done")
