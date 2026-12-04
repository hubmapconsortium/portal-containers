import argparse
from pathlib import Path
from os import path, walk
import shutil

import anndata
from scipy import sparse
from mudata import read_h5mu
from vitessce.data_utils import adata_to_multivec_zarr
from repro_zipfile import ReproducibleZipFile

NUM_MARKER_GENES_TO_VISUALIZE = 5
VAR_CHUNK_SIZE = 10
INPUT_FILE_NAMES = ["secondary_analysis.h5mu"]

# Upstream h5mu files may hold pandas nullable strings (e.g. the obs index), which anndata
# refuses to write by default. Vitessce reads the resulting `nullable-string-array` encoding.
anndata.settings.allow_write_nullable_strings = True

# Annotation obs columns that each get their own per-cluster multivec (genomic profiles).
# The multivec label (3rd element) must match what portal-visualization's
# MultiomicAnndataZarrViewConfBuilder expects. `predicted_label` keeps its legacy "label" name so
# already-processed datasets stay valid.
ANNOTATION_CLUSTER_COLUMNS = [
    ["predicted_label", "Cell Ontology Annotation", "label"],
    ["full_hierarchical_labels", "Full Hierarchical Labels", "full_hierarchical_labels"],
    ["final_level_labels", "Final Level Labels", "final_level_labels"],
    ["CL_Label", "CL Label", "CL_Label"],
]

def main(input_dir, output_dir):
    output_dir.mkdir(exist_ok=True)
    for h5mu_file in INPUT_FILE_NAMES:
        # Raises if the file is missing, rather than leaving an empty output directory.
        mdata = read_h5mu(input_dir / h5mu_file)

        rna, cbg = mdata.mod['rna'], mdata.mod['atac_cbg']
        has_cbb = 'atac_cbb' in mdata.mod
        # Each annotation column present in rna.obs gets its own multivec (genomic profiles).
        present_annotations = [
            col for col in ANNOTATION_CLUSTER_COLUMNS if col[0] in mdata.mod['rna'].obs
        ]

        if has_cbb:
            cbb = mdata.mod['atac_cbb']

        # Marker gene logic copied from anndata-to-ui
        # TODO: Port this logic to the vitessce data utils so we can keep it consistent
        #       between this image and the anndata-to-ui image.
        if "rank_genes_groups" in rna.uns:
            # Handle marker genes by putting top n per cluster in `obs` for `factors` visualization.
            marker_genes = set()
            for i in range(NUM_MARKER_GENES_TO_VISUALIZE):
                rna.obs[f"marker_gene_{str(i)}"] = ["" for v in rna.obs.index]
                for cluster in rna.obs["leiden"].unique():
                    marker_gene = rna.uns["rank_genes_groups"]["names"][i][cluster]
                    rna.obs.loc[rna.obs["leiden"] == cluster, f"marker_gene_{str(i)}"] = marker_gene
                    marker_genes.add(marker_gene)
            rna.var["marker_genes_for_heatmap"] = [
                gene in marker_genes for gene in rna.var.index
            ]
        
        # Dispersion normalization logic copied from anndata-to-ui
        if "dispersions_norm" in rna.var:
            top_dispersion = rna.var["dispersions_norm"].iloc[
                sorted(
                    range(len(rna.var["dispersions_norm"])),
                    key=lambda k: rna.var["dispersions_norm"].iloc[k],
                )[-len(rna.obs['leiden'].unique()) * NUM_MARKER_GENES_TO_VISUALIZE:][0]
            ]
            rna.var["top_highly_variable"] = (
                rna.var["dispersions_norm"] > top_dispersion
            )

        # Copy clusterings from other modalities to RNA and CBB
        mdata.mod['rna'].obs['leiden_wnn'] = mdata.obs['leiden_wnn']
        mdata.mod['rna'].obs['leiden_rna'] = mdata.mod['rna'].obs['leiden']
        mdata.mod['rna'].obs['cluster_atac'] = mdata.mod['atac_cbg'].obs['Clusters']
        if has_cbb:
            mdata.mod['atac_cbb'].obs['leiden_wnn'] = mdata.obs['leiden_wnn']
            mdata.mod['atac_cbb'].obs['leiden_rna'] = mdata.mod['rna'].obs['leiden']
            mdata.mod['atac_cbb'].obs['cluster_atac'] = mdata.mod['atac_cbb'].obs['Clusters']
            for column, _name, _label in present_annotations:
                mdata.mod['atac_cbb'].obs[column] = mdata.mod['rna'].obs[column]

        # Tuples of column name, display name, and modality name prefixes
        cluster_columns = [
            ["leiden_wnn", "Leiden (Weighted Nearest Neighbor)", "wnn"],
            ["leiden_rna", "Leiden (RNA)", "rna"],
            ["cluster_atac", "ArchR Clusters (ATAC)", "cbb"] if has_cbb else None,
            *present_annotations,
        ]
        cluster_columns = [col for col in cluster_columns if col is not None]

        # Store every sparse matrix as CSC. Vitessce slices a CSC column directly for a
        # feature selection -- [indptr[i], indptr[i + 1]) -- while CSR forces a chunk-wise
        # scan of the whole matrix and dense forces a chunk spanning every observation.
        # `X` was previously densified here as a workaround for
        # https://github.com/theislab/anndata/issues/524.
        # `atac_cbb` is left as-is: adata_to_multivec_zarr reads it below, slicing per
        # cluster rather than per feature, so its layout is that step's concern.
        for modality in [rna, cbg]:
            for layer in modality.layers:
                if isinstance(modality.layers[layer], sparse.spmatrix):
                    modality.layers[layer] = modality.layers[layer].tocsc()
        for data_layer in [rna, cbg, mdata]:
            if isinstance(data_layer.X, sparse.spmatrix):
                data_layer.X = data_layer.X.tocsc()

        # It is now possible for adata.X to be empty and have shape (0, 0)
        # so we need to check for that here, otherwise there will
        # be a division by zero error during adata.write_zarr
        # Reference: https://github.com/hubmapconsortium/salmon-rnaseq/blob/dfb0e2a/bin/analysis/scvelo_analysis.py#L69
        chunks = (mdata.shape[0], VAR_CHUNK_SIZE) if mdata.shape[1] >= VAR_CHUNK_SIZE else None
        
        zarr_path = output_dir / (Path(h5mu_file).stem + ".zarr")
        mdata.write_zarr(zarr_path, chunks=chunks)

        zip_path = output_dir / (Path(h5mu_file).stem + ".zarr.zip")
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

        if has_cbb:
            # Create interval column if it is not present in the original data
            if "interval" not in cbb.var:
                cbb.var["interval"] = cbb.var.index
                # NOTE: Matt has confirmed that the ArchR output is in hg38
                # ArchR does not include the `chr` prefix by default, so we are adding it here
                cbb.var["interval"] = cbb.var.apply(lambda row: f"chr{row['chrom']}:{row['bin_start']}-{row['bin_stop']}", axis="columns")

            # Write multivec zarr files for each clustering
            for column, name, mod in cluster_columns:
                zarr_path = output_dir / f"{mod}.multivec.zarr"
                adata_to_multivec_zarr(cbb,
                        zarr_path,
                        obs_set_col=column, obs_set_name=name,
                        obs_set_vals=None, var_interval_col="interval",
                        layer_key=None, assembly="hg38", starting_resolution=5000)

                zip_path = output_dir / f"{mod}.multivec.zarr.zip"
                with ReproducibleZipFile(zip_path, "w") as zf:
                    for root, dirs, files in walk(zarr_path):
                        for file in sorted(files):
                            full_path = path.join(root, file)
                            arcname = path.relpath(full_path, start=zarr_path)
                            zf.write(full_path, arcname=arcname)
                print(f"Zip multivec zarr created: {zip_path}")

                if zarr_path.exists() and zarr_path.is_dir():
                    shutil.rmtree(zarr_path)
                    print(f"Deleted {zarr_path}")
                else:
                    print(f"{zarr_path} does not exist or is not a directory.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=f"Transform Mudata into zarr.")
    parser.add_argument(
        "--input_dir",
        required=True,
        type=Path,
        help="directory containing MuData .h5mu files to read",
    )
    parser.add_argument(
        "--output_dir",
        required=True,
        type=Path,
        help="directory where MuData zarr files should be written",
    )
    args = parser.parse_args()
    main(args.input_dir, args.output_dir)
