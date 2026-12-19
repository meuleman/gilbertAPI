import contextlib
import json
import math
import os
import time
from flask import Blueprint, request
import h5py
import numpy as np
import requests
from common import _CHROMOSOME_RE
from constants import gwas_dir as datadir

# Create a Blueprint
gwas_bp = Blueprint('gwas_bp', __name__)


class CorruptedGWASDataError(ValueError):
    """Raised when a stored GWAS HDF5 record contains malformed or nonfinite data."""


def _open_gwas_h5(h5_file=None):
    if h5_file is not None:
        return contextlib.nullcontext(h5_file)
    return h5py.File(os.path.join(datadir, "ukbb.94_traits.0.5_pip.h5"), 'r')


def _validate_position_args(chromosome, position):
    if not isinstance(chromosome, str) or not _CHROMOSOME_RE.match(chromosome.strip()):
        raise ValueError("Invalid chromosome: must be a valid chromosome name")
    if isinstance(position, (bool, np.bool_)) or not isinstance(position, (int, np.integer)):
        raise ValueError("Invalid position index: must be a non-negative integer")
    pos_int = int(position)
    if pos_int < 0:
        raise ValueError(f"Invalid position index: must be non-negative (got {pos_int})")
    return chromosome.strip(), pos_int


"""
Fetches the traits associated with any genomic position
"""
def fetch_gwas(chromosome, position, h5_file=None):
    chrom, pos_int = _validate_position_args(chromosome, position)
    dataset_name = f"{chrom}:{pos_int}"
    with _open_gwas_h5(h5_file) as f:
        try:
            dataset = f[dataset_name]
        except KeyError:
            return [], []

        if not isinstance(dataset, h5py.Dataset) or dataset.ndim != 2 or dataset.shape[0] < 2:
            raise CorruptedGWASDataError(
                f"Malformed GWAS record for {dataset_name}: expected 2D array with at least 2 rows"
            )

        data = dataset[:]

        if data.shape[1] == 0:
            return [], []

        # Validate scores are finite real numbers before emitting JSON
        try:
            raw_scores = np.asarray(data[1], dtype=float)
        except (TypeError, ValueError) as exc:
            raise CorruptedGWASDataError(
                f"Non-numeric GWAS scores in stored record for {dataset_name}"
            ) from exc
        if not np.all(np.isfinite(raw_scores)):
            raise CorruptedGWASDataError(
                f"Nonfinite GWAS score in stored record for {dataset_name}"
            )
        scores = [float(s) for s in raw_scores]
        if not all(math.isfinite(s) for s in scores):
            raise CorruptedGWASDataError(
                f"Nonfinite GWAS score in stored record for {dataset_name}"
            )

        # Validate trait indices are finite integers within bounds of f['traits']
        try:
            raw_trait_indices = np.asarray(data[0], dtype=float)
        except (TypeError, ValueError) as exc:
            raise CorruptedGWASDataError(
                f"Non-numeric trait indices in stored record for {dataset_name}"
            ) from exc
        if not np.all(np.isfinite(raw_trait_indices)) or not np.all(
            np.floor(raw_trait_indices) == raw_trait_indices
        ):
            raise CorruptedGWASDataError(f"Malformed trait indices for {dataset_name}")

        trait_indices = raw_trait_indices.astype(int)
        if 'traits' not in f:
            raise CorruptedGWASDataError("GWAS HDF5 store is missing 'traits' metadata dataset")
        traits_dataset = f['traits']
        if not isinstance(traits_dataset, h5py.Dataset) or traits_dataset.ndim != 1:
            raise CorruptedGWASDataError("GWAS HDF5 store 'traits' metadata must be a 1D dataset")
        num_traits = len(traits_dataset)
        if np.any((trait_indices < 0) | (trait_indices >= num_traits)):
            raise IndexError(
                f"Trait index out of range for {dataset_name} (valid: 0..{num_traits - 1})"
            )

        unique_trait_indices = np.unique(trait_indices)
        # collect trait names (decode fixed-width and variable-length byte strings cleanly)
        raw_trait_names = traits_dataset[unique_trait_indices]
        unique_trait_names = [
            t.decode("utf-8", errors="replace") if isinstance(t, (bytes, np.bytes_)) else str(t)
            for t in raw_trait_names
        ]
        index2trait = {i: t for i, t in zip(unique_trait_indices, unique_trait_names)}
        trait_names = list(map(index2trait.get, trait_indices))

    return trait_names, scores


"""
Endpoint for collecting the GWAS associations for any set of order 14 single bp positions
"""
@gwas_bp.route("gwas_for_positions", methods=['POST'])
def gwas_for_positions():
    request_info = request.get_json(silent=True)
    if (
        not isinstance(request_info, dict)
        or 'positions' not in request_info
        or not isinstance(request_info['positions'], list)
    ):
        return json.dumps({"error": "Missing or invalid parameter: positions"}, allow_nan=False), 400

    positions = request_info['positions']  # [{chromosome, index}, ...]
    validated_positions = []
    for idx, position in enumerate(positions):
        if not isinstance(position, dict):
            return json.dumps({"error": f"Invalid position entry at index {idx}"}, allow_nan=False), 400
        try:
            chrom, pos_int = _validate_position_args(position.get('chromosome'), position.get('index'))
        except ValueError as exc:
            return json.dumps({"error": f"Invalid position entry at index {idx}: {exc}"}, allow_nan=False), 400
        validated_positions.append((chrom, pos_int))

    t = time.time()
    return_object = []
    if validated_positions:
        try:
            with _open_gwas_h5() as f:
                for chrom, pos_int in validated_positions:
                    trait_names, scores = fetch_gwas(chrom, pos_int, h5_file=f)
                    return_object.append(
                        {
                            "chromosome": chrom,
                            "index": pos_int,
                            "trait_names": trait_names,
                            "scores": scores,
                        }
                    )
        except (CorruptedGWASDataError, IndexError) as exc:
            return json.dumps({"error": str(exc)}, allow_nan=False), 500
        except OSError:
            return json.dumps({"error": "Failed to read GWAS data store"}, allow_nan=False), 500

    print(return_object)
    print(f"Time taken to fetch gwas data for {len(positions)} positions: ", time.time() - t)

    return json.dumps(return_object, allow_nan=False)
