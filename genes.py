from flask import Blueprint, jsonify, request
from common import hilbert_pos_to_order
# import os
import time
import json
from constants import full_gene_path
from common import tabix_query, hilbert_pos_to_order

# Create a Blueprint
genes_bp = Blueprint('genes_bp', __name__)

_MISSING_GENE_NAMES = {"", "none", "null", "undefined", "nan"}


def _clean_gene_name(value):
    """Normalize placeholder missing gene names from BioMart BED exports to None."""
    if value is None:
        return None
    text = str(value).strip()
    if text.lower() in _MISSING_GENE_NAMES:
        return None
    return text


"""
Collects genes overlapping each segment
"""
def get_genes_for_regions(regions):
    start = time.time()
    print(f"Collecting genes for {len(regions)} regions", flush=True)

    genes = []
    for r in regions:
        if "coordinates" in r:
            r_coordinates = r["coordinates"]
            r_start = int(r_coordinates.split(":")[1].split("-")[0])
            r_end = int(r_coordinates.split(":")[1].split("-")[1])
        else:
            r_order = int(r["order"])
            r_chrm = r["chromosome"]
            r_i = r["i"]
            r_start = hilbert_pos_to_order(r_i, r_order, 14)
            r_end = hilbert_pos_to_order(r_i + 1, r_order, 14)
            r_coordinates = f"{r_chrm}:{r_start}-{r_end}"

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
                'description': str(g[10]),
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
    genes = get_genes_for_regions(regions)

    return genes
