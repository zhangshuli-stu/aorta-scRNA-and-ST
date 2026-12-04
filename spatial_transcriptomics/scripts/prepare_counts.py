#!/usr/bin/env python3
"""Load published counts and registered coordinates for the two aorta cohorts."""

import argparse
import gzip
import hashlib
import io
import json
from pathlib import Path
import sys
import tarfile

import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread


COHORTS = ["GSE352523", "GSE241870"]
META = ["dataset_id", "sample_id", "donor_id", "disease", "subgroup", "sampling_region", "unit"]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def member(archive, files, sample, suffix):
    name, = [name for name in files if name.startswith(sample + "_") and name.endswith(suffix)]
    with archive.extractfile(name) as stream:
        data = stream.read()
    return gzip.decompress(data)


def load_visium(source, files, sample, units, collapse):
    barcodes = member(source, files, sample, "_barcodes.tsv.gz").decode().splitlines()
    annotation = pd.read_csv(io.BytesIO(member(source, files, sample, "_features.tsv.gz")),
                             sep="\t", header=None, dtype=str)
    matrix = mmread(io.BytesIO(member(source, files, sample, "_matrix.mtx.gz"))).tocsc()
    require(matrix.shape == (len(annotation), len(barcodes)), f"{sample}: matrix dimensions")
    keep = annotation[2].eq("Gene Expression")
    matrix, genes = collapse(matrix[keep.to_numpy()], annotation.loc[keep, 1])
    raw = member(source, files, sample, "_tissue_positions_list.csv.gz")
    header = 0 if raw.splitlines()[0].lower().startswith(b"barcode,") else None
    pos = pd.read_csv(io.BytesIO(raw), header=header,
                      names=["barcode", "in_tissue", "array_row", "array_col", "y_fullres", "x_fullres"])
    pos = pos.set_index("barcode", verify_integrity=True).loc[barcodes]
    cols = ["in_tissue", "array_row", "array_col", "y_fullres", "x_fullres"]
    require(pos[cols].equals(units.loc[barcodes, cols]), f"{sample}: original coordinates differ")
    scale = json.loads(member(source, files, sample, "_scalefactors_json.json.gz"))["tissue_hires_scalef"]
    xy = pos[["x_fullres", "y_fullres"]].set_axis(["x", "y"], axis=1) * scale
    return matrix, genes, barcodes, xy


def load_merscope(source, files, sample, units, collapse):
    data = member(source, files, sample, "_Cell_byGene_Matrix.txt.gz")
    delim = "\t" if b"\t" in data.splitlines()[0] else ","
    barcodes = data.splitlines()[0].decode().split(delim)
    expr = pd.read_csv(io.BytesIO(data), sep=delim, skiprows=1, header=None,
                       names=["gene", *barcodes], index_col="gene")
    controls = expr.index.str.contains("^(?:blank|negative|control|unused)", case=False, regex=True)
    require(np.array_equal(expr.loc[controls].sum(axis=0), units.loc[barcodes, "negative_control_counts"]),
            f"{sample}: negative-control count mismatch")
    expr = expr.loc[~controls]
    matrix, genes = collapse(sparse.csc_matrix(expr.to_numpy(dtype=np.int32)), expr.index)
    return matrix, genes, barcodes, units.loc[barcodes, ["x", "y"]]


def write_counts(path, matrix, genes, obs):
    with h5py.File(path, "w") as f:
        f.attrs["shape"] = matrix.shape
        for name, values in [("data", matrix.data), ("indices", matrix.indices), ("indptr", matrix.indptr)]:
            f.create_dataset(name, data=values.astype(np.int32), compression="gzip", compression_opts=2)
        for name, values in [("genes", genes), ("unit_ids", obs.index)]:
            f.create_dataset(name, data=np.asarray(values, dtype=object), dtype=h5py.string_dtype("utf-8"))


def prepare(root, out, cohort, sections):
    sys.path.insert(0, str(root / "scripts"))
    from map_spatial import collapse_symbols
    archive_path = root / "raw" / cohort / f"{cohort}_RAW.tar"
    target = out / cohort
    target.mkdir(parents=True, exist_ok=True)
    inventories = []
    parts = []
    metadata = []
    with tarfile.open(archive_path) as source:
        files = source.getnames()
        for row in sections.itertuples(index=False):
            sample = row.sample_id
            orig = root / "standardized" / cohort / sample / "units.tsv.gz"
            units = pd.read_csv(orig, sep="\t", dtype={"barcode": str}).set_index("barcode", verify_integrity=True)
            load = load_visium if cohort == "GSE352523" else load_merscope
            matrix, genes, ids, xy = load(source, files, sample, units, collapse_symbols)
            require(units.index.equals(pd.Index(ids)), f"{sample}: original barcode order mismatch")
            total = np.asarray(matrix.sum(axis=0)).ravel()
            n_features = np.asarray((matrix > 0).sum(axis=0)).ravel()
            require(np.array_equal(total, units.total_counts) and np.array_equal(n_features, units.detected_genes),
                    f"{sample}: full-matrix QC disagrees with existing values")
            tissue = units.in_tissue.eq(1)
            has_xy = np.isfinite(xy).all(axis=1)
            if cohort == "GSE352523":
                mito = genes.str.upper().str.startswith("MT-")
                fraction = np.divide(np.asarray(matrix[mito].sum(axis=0)).ravel(), total,
                                     out=np.full(len(ids), np.nan), where=total > 0) if mito.sum() >= 3 else np.full(len(ids), np.nan)
                passed = tissue & has_xy & units.in_image & (total >= 100) & (n_features >= 200) & ~(fraction > .30)
            else:
                passed = tissue & has_xy & (total >= 10) & (n_features >= 5)
            require(passed.equals(units.qc_pass), f"{sample}: QC replay mismatch")
            metadata_section = units.loc[passed, ["total_counts", "detected_genes", "mito_fraction"]].copy()
            metadata_section = metadata_section.join(xy).assign(barcode=metadata_section.index)
            for field in META:
                metadata_section[field] = getattr(row, field)
            metadata_section.index = pd.Index(sample + "__" + metadata_section["barcode"], name="unit_id")
            inventories.append({**{field:getattr(row, field) for field in META},
                                "n_matrix_units":len(ids), "n_qc_pass":int(passed.sum()),
                                "n_no_coordinates":int((~has_xy).sum()), "panel_features":len(genes),
                                "median_pass_counts":float(np.median(total[passed])),
                                "median_pass_genes":float(np.median(n_features[passed]))})
            metadata.append(metadata_section)
            parts.append((genes, matrix[:,passed.to_numpy()].tocsc()))
            print(f"{sample}: {int(passed.sum())}/{len(ids)} passed raw QC", flush=True)
    genes = parts[0][0]
    for other, _ in parts[1:]:
        genes = genes.intersection(other, sort=False)
    require(len(genes) >= 100, f"{cohort}: insufficient shared measured features")
    counts = sparse.hstack([matrix[index.get_indexer(genes)] for index,matrix in parts], format="csc")
    counts.sort_indices()
    obs = pd.concat(metadata, verify_integrity=True)
    write_counts(target / "counts_csc.h5", counts, genes, obs)
    obs.to_csv(target / "units.tsv.gz", sep="\t", compression="gzip")
    pd.DataFrame(inventories).to_csv(target / "section_qc.tsv", sep="\t", index=False)
    with archive_path.open("rb") as stream:
        checksum = hashlib.file_digest(stream, "sha256").hexdigest()
    (target / "source_archive.sha256").write_text(f"{checksum}  {archive_path.name}\n")
    print(f"{cohort}: {len(genes)} shared measured genes, {len(obs)} QC-passing units", flush=True)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    cli.add_argument("out", type=Path)
    cli.add_argument("--cohorts", nargs="+", choices=COHORTS, default=COHORTS)
    args = cli.parse_args()
    root = args.root.resolve()
    q = pd.read_csv(root / "results/section_qc.tsv", sep="\t")
    for cohort in args.cohorts:
        prepare(root, args.out, cohort, q.loc[q.dataset_id.eq(cohort)])


if __name__ == "__main__":
    main()
