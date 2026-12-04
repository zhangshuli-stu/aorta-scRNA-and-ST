#!/usr/bin/env python3
"""Rebuild the MERSCOPE author-filtered matrix and audit the Visium cutoff."""
import argparse
from pathlib import Path
import sys
import tarfile

import numpy as np
import pandas as pd
from scipy.sparse import hstack


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    root, out = args.root.resolve(), args.out
    out.mkdir(parents=True, exist_ok=True)
    sys.path[:0] = [str(root / "scripts"), str(root / "standardized_reanalysis" / "scripts")]
    from map_spatial import collapse_symbols
    from prepare_counts import load_merscope, write_counts

    qc = pd.read_csv(root / "results/section_qc.tsv", sep="\t")
    summary = []
    meta, chunks = [], []
    with tarfile.open(root / "raw/GSE241870/GSE241870_RAW.tar") as archive:
        files = archive.getnames()
        for rec in qc.itertuples():
            cohort, sample = rec.dataset_id, rec.sample_id
            if cohort not in {"GSE241870", "GSE352523"}:
                continue
            units = pd.read_csv(root / f"standardized/{cohort}/{sample}/units.tsv.gz", sep="\t",
                                dtype={"barcode":str}).set_index("barcode",verify_integrity=True)
            if cohort == "GSE352523":
                paper = units.detected_genes.ge(200)
            else:
                counts, genes, barcodes, _ = load_merscope(archive, files, sample, units, collapse_symbols)
                if not units.index.equals(pd.Index(barcodes)):
                    raise ValueError(f"{sample}: raw barcode order mismatch")
                totals = np.asarray(counts.sum(axis=0)).ravel()
                if not np.array_equal(totals, units.total_counts):
                    raise ValueError(f"{sample}: original counts mismatch")
                paper = units.total_counts.ge(20)
                if chunks and not genes.equals(chunks[0][0]):
                    raise ValueError("MERSCOPE features differ across sections")
                chunks.append((genes, counts[:,paper.to_numpy()]))
                m = units.loc[paper, ["total_counts","detected_genes","x","y","has_coordinate"]].copy()
                m.insert(0,"barcode",m.index)
                m.index = pd.Index(sample + "__" + m.index, name="unit_id")
                meta.append(m.assign(sample_id=sample, donor_id=rec.donor_id, disease=rec.disease, subgroup=rec.subgroup))
            summary.append(dict(dataset_id=cohort,sample_id=sample,donor_id=rec.donor_id,
                                n_published=len(units), n_paper_filter=int(paper.sum()),
                                n_previous_qc=int(units.qc_pass.sum()), n_shared=int((units.qc_pass&paper).sum()),
                                n_filter_only=int((~units.qc_pass&paper).sum()),
                                n_previous_only=int((units.qc_pass&~paper).sum()),
                                n_filter_missing_coords=int((paper&~units.has_coordinate).sum())))
    obs = pd.concat(meta,verify_integrity=True)
    merged = hstack([x[1] for x in chunks],format="csc")
    write_counts(out / "merscope_paper_counts.h5", merged, chunks[0][0], obs)
    obs.to_csv(out / "merscope_paper_units.tsv.gz",sep="\t",compression="gzip")
    pd.DataFrame(summary).to_csv(out / "paper_filter_audit.tsv",sep="\t",index=False)
    print(f"Published MERSCOPE cutoff retained {len(obs)} cells",flush=True)


if __name__=="__main__":
    main()
