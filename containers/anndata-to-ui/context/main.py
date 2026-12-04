import argparse
from time import time
from pathlib import Path
from os import path, walk
import shutil
import zarr
from scipy import sparse
import anndata
from anndata import read_h5ad
from repro_zipfile import ReproducibleZipFile


NUM_MARKER_GENES_TO_VISUALIZE = 5
VAR_CHUNK_SIZE = 10
SECONDARY_ANALYSIS = "secondary_analysis.h5ad"
SCVELO_ANNOTATED = "scvelo_annotated.h5ad"

# Upstream h5ad files may hold pandas nullable strings (e.g. the obs index), which anndata
# refuses to write by default. Vitessce reads the resulting `nullable-string-array` encoding.
anndata.settings.allow_write_nullable_strings = True


def main(input_dir, output_dir):
    output_dir.mkdir(exist_ok=True)
    # Either file may be absent, but an empty output directory means the upstream step failed.
    h5ad_files = [f for f in [SECONDARY_ANALYSIS, SCVELO_ANNOTATED] if (input_dir / f).exists()]
    if not h5ad_files:
        raise FileNotFoundError(f"Neither {SECONDARY_ANALYSIS} nor {SCVELO_ANNOTATED} is in {input_dir}")
    for h5ad_file in h5ad_files:
        print(f"Processing {h5ad_file}")
        adata = read_h5ad(input_dir / h5ad_file)
        if "rank_genes_groups" in adata.uns:
            # Handle marker genes by putting top n per cluster in `obs` for `factors` visualization.
            marker_genes = set()
            for i in range(NUM_MARKER_GENES_TO_VISUALIZE):
                adata.obs[f"marker_gene_{str(i)}"] = ["" for v in adata.obs.index]
                for cluster in adata.obs["leiden"].unique():
                    marker_gene = adata.uns["rank_genes_groups"]["names"][i][cluster]
                    adata.obs.loc[adata.obs["leiden"] == cluster, f"marker_gene_{str(i)}"] = marker_gene
                    marker_genes.add(marker_gene)
            adata.var["marker_genes_for_heatmap"] = [
                gene in marker_genes for gene in adata.var.index
            ]
        if "dispersions_norm" in adata.var:
            top_dispersion = adata.var["dispersions_norm"].iloc[
                sorted(
                    range(len(adata.var["dispersions_norm"])),
                    key=lambda k: adata.var["dispersions_norm"].iloc[k],
                )[-len(adata.obs['leiden'].unique()) * NUM_MARKER_GENES_TO_VISUALIZE:][0]
            ]
            adata.var["top_highly_variable"] = (
                adata.var["dispersions_norm"] > top_dispersion
            )
        # All data from secondary_analysis is scaled at the moment to zero-mean unit-variance
        # https://github.com/hubmapconsortium/salmon-rnaseq/blob/master/bin/analysis/scanpy_entry_point.py#L31-L33
        # We currently cannot visualize this in Vitessce so we replace `X` with the log-normalized raw counts:
        # https://github.com/hubmapconsortium/salmon-rnaseq/commit/9cf1dd4dbe4538b565a0355f56399d3587827eff
        # Ideally, we should be able to manage the `layers` and `X` simultaneously in `zarr` but currently we cannot:
        # https://github.com/theislab/anndata/issues/524
        if (SECONDARY_ANALYSIS == h5ad_file):
            adata.layers['scaled'] = adata.X.copy()
            adata.X = adata.layers['unscaled'].copy()

        # Store every sparse matrix as CSC. Vitessce slices a CSC column directly for a
        # feature selection -- [indptr[i], indptr[i + 1]) -- while CSR forces a chunk-wise
        # scan of the whole matrix and dense forces a chunk spanning every observation.
        # This runs after the swap above so that `scaled` -- which takes its values from
        # the pre-swap `X` -- is converted too. `X` was previously densified here as a
        # workaround for https://github.com/theislab/anndata/issues/524.
        for layer in adata.layers:
            if isinstance(adata.layers[layer], sparse.spmatrix):
                adata.layers[layer] = adata.layers[layer].tocsc()
        if isinstance(adata.X, sparse.spmatrix):
            adata.X = adata.X.tocsc()
        
        # It is now possible for adata.X to be empty and have shape (0, 0)
        # so we need to check for that here, otherwise there will
        # be a division by zero error during adata.write_zarr
        # Reference: https://github.com/hubmapconsortium/salmon-rnaseq/blob/dfb0e2a/bin/analysis/scvelo_analysis.py#L69
        chunks = (adata.shape[0], VAR_CHUNK_SIZE) if adata.shape[1] >= VAR_CHUNK_SIZE else None
        zarr_path = output_dir / (Path(h5ad_file).stem + ".zarr")
        adata.write_zarr(zarr_path, chunks=chunks)

        zip_path = output_dir / (Path(h5ad_file).stem + ".zarr.zip")

        with ReproducibleZipFile(zip_path, "w") as zf:
            for root, dirs, files in walk(zarr_path):
                for file in sorted(files):
                    full_path = path.join(root, file)
                    arcname = path.relpath(full_path, start=zarr_path)
                    zf.write(full_path, arcname=arcname)
                    print("Zip zarr created")

        if zarr_path.exists() and zarr_path.is_dir():
            shutil.rmtree(zarr_path)
            print(f"Deleted {zarr_path}")
        else:
            print(f"{zarr_path} does not exist or is not a directory.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=f"Transform Anndata into zarr.")
    parser.add_argument(
        "--input_dir",
        required=True,
        type=Path,
        help="directory containing AnnData .h5ad files to read",
    )
    parser.add_argument(
        "--output_dir",
        required=True,
        type=Path,
        help="directory where AnnData zarr files should be written",
    )
    args = parser.parse_args()
    main(args.input_dir, args.output_dir)
