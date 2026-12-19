import contextlib
from flask import Blueprint, request
import numpy as np
import requests
import json
import h5py
import os
import time
from constants import gwas_dir as datadir

# Create a Blueprint
gwas_bp = Blueprint('gwas_bp', __name__)


def _open_gwas_h5(h5_file=None):
    if h5_file is not None:
        return contextlib.nullcontext(h5_file)
    return h5py.File(os.path.join(datadir, "ukbb.94_traits.0.5_pip.h5"), 'r')


"""
Fetches the traits associated with any genomic position
"""
def fetch_gwas(chromosome, position, h5_file=None):
    dataset_name = f"{chromosome}:{position}"
    with _open_gwas_h5(h5_file) as f:
        try:
            dataset = f[dataset_name]
        except KeyError:
            return [], []

        data = dataset[:]
        if data.ndim != 2 or data.shape[0] < 2:
            raise ValueError(f"Malformed GWAS record for {dataset_name}: expected 2D array with at least 2 rows")

        if data.shape[1] == 0:
            return [], []

        # scores
        scores = data[1].tolist()

        # traits
        raw_trait_indices = data[0]
        if not np.all(np.isfinite(raw_trait_indices)) or not np.all(np.floor(raw_trait_indices) == raw_trait_indices):
            raise ValueError(f"Malformed trait indices for {dataset_name}")

        trait_indices = raw_trait_indices.astype(int)
        traits_dataset = f['traits']
        num_traits = len(traits_dataset)
        if np.any((trait_indices < 0) | (trait_indices >= num_traits)):
            raise IndexError(f"Trait index out of range for {dataset_name} (valid: 0..{num_traits - 1})")

        unique_trait_indices = np.unique(trait_indices)
        # collect trait names
        unique_trait_names = traits_dataset[unique_trait_indices].astype(str)
        index2trait = {i: t for i, t in zip(unique_trait_indices, unique_trait_names)}
        trait_names = list(map(index2trait.get, trait_indices))

    return trait_names, scores


"""
Endpoint for collecting the GWAS associations for any set of order 14 single bp positions
"""
@gwas_bp.route("gwas_for_positions", methods=['POST'])
def gwas_for_positions():
    request_info = request.get_json(silent=True)
    if not isinstance(request_info, dict) or 'positions' not in request_info or not isinstance(request_info['positions'], list):
        return json.dumps({"error": "Missing or invalid parameter: positions"}), 400

    positions = request_info['positions']  # [{chromosome, index}, ...]
    for idx, position in enumerate(positions):
        if (
            not isinstance(position, dict)
            or not isinstance(position.get('chromosome'), str)
            or not position['chromosome'].strip()
            or isinstance(position.get('index'), bool)
            or not isinstance(position.get('index'), int)
        ):
            return json.dumps({"error": f"Invalid position entry at index {idx}"}), 400

    t = time.time()
    return_object = []
    if positions:
        try:
            with _open_gwas_h5() as f:
                for position in positions:
                    trait_names, scores = fetch_gwas(position['chromosome'], position['index'], h5_file=f)
                    return_object.append(
                        {
                            "chromosome": position['chromosome'],
                            "index": position['index'],
                            "trait_names": trait_names,
                            "scores": scores
                        }
                    )
        except IndexError as e:
            return json.dumps({"error": str(e)}), 404
        except ValueError as e:
            return json.dumps({"error": str(e)}), 400

    print(return_object)

    print(f"Time taken to fetch gwas data for {len(positions)} positions: ", time.time() - t)

    return json.dumps(return_object)