from flask import Blueprint, jsonify, request
import numpy as np
import re
import time
import json
from constants import full_gene_path
from common import (
    TabixQueryError,
    _CHROMOSOME_RE,
    _PLACEHOLDER_GENE_NAMES,
    format_tabix_interval,
    hilbert_pos_to_order,
    tabix_query,
)

# Create a Blueprint
genes_bp = Blueprint('genes_bp', __name__)

_MISSING_GENE_NAMES = _PLACEHOLDER_GENE_NAMES | {""}
_COORDS_RE = re.compile(r"^([^:\s/-][^:\s/]*):(\d+)-(\d+)$")
_CHROM_RE = _CHROMOSOME_RE


def _clean_gene_name(value):
    """Normalize placeholder missing gene names from BioMart BED exports to None."""
    if value is None:
        return None
    text = str(value).strip()
    if text.lower() in _MISSING_GENE_NAMES:
        return None
    return text


def _parse_int_field(value, field_name, idx):
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(f"Region at index {idx} has invalid '{field_name}'")
    if isinstance(value, (int, np.integer)):
        return int(value)
    if isinstance(value, str):
        text = value.strip()
        if text and (text.isdigit() or (text[0] == "-" and text[1:].isdigit())):
            return int(text)
    raise ValueError(f"Region at index {idx} has invalid '{field_name}'")


def _parse_region_queries(regions):
    """Validate and resolve every region entry before spawning any child process."""
    parsed = []
    for idx, r in enumerate(regions):
        if not isinstance(r, dict):
            raise ValueError(f"Region at index {idx} must be an object")

        if "coordinates" in r:
            r_coordinates = r["coordinates"]
            if not isinstance(r_coordinates, str):
                raise ValueError(f"Region at index {idx} has malformed 'coordinates'")
            match = _COORDS_RE.match(r_coordinates.strip())
            if not match:
                raise ValueError(f"Region at index {idx} has malformed 'coordinates'")
            r_chrm = match.group(1)
            r_start = int(match.group(2))
            r_end = int(match.group(3))
            if r_end <= r_start:
                raise ValueError(f"Region at index {idx} has 'coordinates' end <= start")
            r_coordinates = format_tabix_interval(r_chrm, r_start, r_end)
        else:
            missing = [k for k in ("chromosome", "order", "i") if k not in r]
            if missing:
                raise ValueError(
                    f"Region at index {idx} missing required field(s): {', '.join(missing)}"
                )
            r_chrm = r["chromosome"]
            if not isinstance(r_chrm, str) or not _CHROM_RE.match(r_chrm.strip()):
                raise ValueError(f"Region at index {idx} has invalid 'chromosome'")
            r_chrm = r_chrm.strip()
            r_order = _parse_int_field(r["order"], "order", idx)
            if r_order < 0 or r_order > 14:
                raise ValueError(f"Region at index {idx} has out-of-range 'order'")
            r_i = _parse_int_field(r["i"], "i", idx)
            if r_i < 0:
                raise ValueError(f"Region at index {idx} has negative 'i'")
            r_start = int(hilbert_pos_to_order(r_i, r_order, 14))
            r_end = int(hilbert_pos_to_order(r_i + 1, r_order, 14))
            r_coordinates = format_tabix_interval(r_chrm, r_start, r_end)

        parsed.append((r_coordinates, r_start, r_end))
    return parsed


"""
Collects genes overlapping each segment
"""
def get_genes_for_regions(regions):
    start = time.time()
    print(f"Collecting genes for {len(regions)} regions", flush=True)

    region_queries = _parse_region_queries(regions)

    genes = []
    for r_coordinates, r_start, r_end in region_queries:
        # attach genes overlapping region
        r_genes = tabix_query(r_coordinates, full_gene_path)
        r_genes_parsed = [
            {
                'chromosome': str(g[0]), 
                'domain_start': int(g[1]),
                'domain_end': int(g[2]),
                'name': _clean_gene_name(g[3]),
                'stable_ID': str(g[4]),
                'strand': int(g[5]),
                'start': int(g[6]),
                'end': int(g[7]),
                'description': str(g[10]) if len(g) > 10 else '',
                'in_gene': bool(
                    (
                        ((r_start <= int(g[6])) and (r_end > int(g[6]))) or 
                        ((r_start < int(g[7])) and (r_end >= int(g[7]))) or 
                        ((r_start > int(g[6])) and (r_end < int(g[7])))
                    )
                )
            } for g in r_genes
        ]
        genes.append(r_genes_parsed)

    print(f"Time to collect genes: {time.time() - start}", flush=True)
    return json.dumps({"genes": genes})


"""
Endpoint to collect genes for each segment
"""
@genes_bp.route("fetch_genes", methods=['POST'])
def fetch_genes():

    request_info = request.get_json(silent=True)
    if not isinstance(request_info, dict) or not isinstance(request_info.get('regions'), list):
        return jsonify({"error": "Request JSON must include a 'regions' list"}), 400
    regions = request_info['regions'] # [{chromosome, order, i}, ...] or [{coordinates}, ...]

    # collect genes for each segment
    try:
        genes = get_genes_for_regions(regions)
    except ValueError as exc:
        return jsonify({"error": str(exc)}), 400
    except TabixQueryError:
        return jsonify({"error": "Gene annotation query failed"}), 503

    return genes
