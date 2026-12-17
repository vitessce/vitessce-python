# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "snapatac2==2.10.0",
#   "umap-learn",
#   "pandas",
#   "numpy",
# ]
# ///
"""Compute a CUT&Tag gene score matrix (and a tile-based clustering / UMAP) from a fragments file with SnapATAC2.

The gene score of a gene is the number of fragment insertions in its gene body plus 2 kb upstream (SnapATAC2
`make_gene_matrix`, with the GENCODE mm10 annotation). Clusters and UMAP are computed from a 5 kb tile matrix
(5 kb tiles, rather than the 500 bp default, suit the broad domains of H3K27me3).
"""
import argparse

import numpy as np
import pandas as pd
import snapatac2 as snap


def read_in_tissue_barcodes(positions_path):
    # Space Ranger v1 style tissue_positions_list.csv (no header):
    # barcode, in_tissue, array_row, array_col, pxl_row_in_fullres, pxl_col_in_fullres
    pos = pd.read_csv(positions_path, header=None, names=["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"])
    return pos.loc[pos["in_tissue"] == 1, "barcode"].astype(str).tolist()


def compute(fragments_path, positions_path, output_path, n_jobs):
    # The fragment file spells barcodes with a "-1" suffix.
    whitelist = [f"{b}-1" for b in read_in_tissue_barcodes(positions_path)]

    data = snap.pp.import_fragments(
        fragments_path,
        chrom_sizes=snap.genome.mm10,
        file=None,  # in memory
        sorted_by_barcode=False,
        min_num_fragments=0,
        whitelist=whitelist,
        n_jobs=n_jobs,
    )
    print(data)

    # Tile matrix -> spectral embedding -> clusters and UMAP.
    snap.pp.add_tile_matrix(data, bin_size=5000, n_jobs=n_jobs)
    snap.pp.select_features(data, n_features=50000, n_jobs=n_jobs)
    snap.tl.spectral(data)
    snap.pp.knn(data)
    snap.tl.leiden(data, resolution=0.8)
    snap.tl.umap(data)

    # Gene scores (gene body + 2 kb upstream).
    gene = snap.pp.make_gene_matrix(data, gene_anno=snap.genome.mm10)
    gene.obs["leiden"] = data.obs["leiden"].to_numpy()
    gene.obs["n_fragment"] = data.obs["n_fragment"].to_numpy()
    gene.obsm["X_umap"] = np.asarray(data.obsm["X_umap"], dtype=np.float32)
    gene.obs.index = [b.removesuffix("-1") for b in gene.obs_names]
    gene.var_names_make_unique()
    print(gene)
    gene.write_h5ad(output_path)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('-f', '--fragments', type=str, required=True, help='Input fragments .tsv.gz file')
    parser.add_argument('-p', '--positions', type=str, required=True, help='Input tissue_positions_list.csv file')
    parser.add_argument('-o', '--output', type=str, required=True, help='Output gene score .h5ad file')
    parser.add_argument('-j', '--n_jobs', type=int, default=4, help='Number of threads')
    args = parser.parse_args()
    compute(args.fragments, args.positions, args.output, args.n_jobs)
