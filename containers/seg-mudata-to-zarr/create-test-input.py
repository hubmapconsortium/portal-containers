import argparse
from pathlib import Path
from os import mkdir

import anndata
from mudata import MuData
from anndata import AnnData
from numpy import array, float32
from pandas import DataFrame, Index

file_name ='objects'

def create_h5mu(h5mu_path):
    obs_dim = 15
    var_dim = 3
    num_repeats = 5

    data = array(
        [[i for i in range(var_dim)] for _ in range(obs_dim)],
        dtype=float32
    )

    obs_metadata = {
        'source file': ['file_{}'.format(i % num_repeats) for i in range(obs_dim)],
        'mask name': ['mask_{}'.format(i % num_repeats) for i in range(obs_dim)],
        'mask id': ['mask_id_{}'.format(i % num_repeats) for i in range(obs_dim)],
        'protocol for mask creation (DOI)': ['doi_{}'.format(i % num_repeats) for i in range(obs_dim)],
        'annotation tool': ['tool_{}'.format(i % num_repeats) for i in range(obs_dim)],
    }

    obsm_data = {
        'X_spatial': array([[0, 1, 1] for _ in range(obs_dim)], dtype=float32),
        'morphology': array([[0, 1, 1] for _ in range(obs_dim)], dtype=float32),
        'ontology': array([[0, 1, 1] for _ in range(obs_dim)], dtype=float32),
    }
    # String index to avoid anndata's numeric-index warning. It is nullable, as in some
    # upstream files: the container must be able to write it.
    obs_df = DataFrame(obs_metadata, index=Index([str(i) for i in range(obs_dim)], dtype="string"))

    adata = AnnData(
        X=data,
        obs=obs_df,
        obsm=obsm_data
    )

    mdata = MuData({'default': adata})
    # Real inputs carry centroids as a DataFrame in the global obsm, which is where
    # portal-visualization points Vitessce (obsm/X_spatial).
    mdata.obsm['X_spatial'] = DataFrame(
        {'x': [float(i) for i in range(obs_dim)], 'y': [float(i) * 2 for i in range(obs_dim)]},
        index=mdata.obs_names,
    )
    mdata.write(h5mu_path)


def main(output_dir):
    anndata.settings.allow_write_nullable_strings = True
    try:
        mkdir(output_dir)
    except FileExistsError:
        pass
    h5mu_path = Path(output_dir) / f"{file_name}.h5mu"
    create_h5mu(h5mu_path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description=f"""
            Creates a minimal mudata input fixture,
            with a structure similar to what we'll actually receive.
        """
    )
    parser.add_argument(
        "dest", help="Directory where test files should be written")
    args = parser.parse_args()
    main(args.dest)
