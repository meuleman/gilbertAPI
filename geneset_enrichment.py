import json
from flask import Blueprint, request
import numpy as np
from common import DEFAULT_THRESHOLD, validate_p_threshold
from constants import geneset_enrichment as geneset_engine


# Create a Blueprint
geneset_enrichment_bp = Blueprint('geneset_enrichment_bp', __name__)


# Route handlers
@geneset_enrichment_bp.route("geneset_enrichment", methods=['POST'])
def geneset_enrichment():
    """
    Endpoint for calculating enrichment for genesets given a list of genes
    
    Request:
        genes (list): List of gene names
        threshold (float, optional): P-value threshold, default 0.05
        membership (bool, optional): Whether to return membership, default False
        bonferroni (bool, optional): Whether to apply Bonferroni correction, default False
        
    Returns:
        JSON: List of enriched genesets with statistics
    """
    try:
        request_info = request.get_json(silent=True)
        if not isinstance(request_info, dict) or "genes" not in request_info:
            return json.dumps({"error": "Missing required parameter: genes"}, allow_nan=False), 400
        
        genes_for_test = request_info["genes"]
        if not isinstance(genes_for_test, list):
            return json.dumps({"error": "Parameter 'genes' must be a list"}, allow_nan=False), 400

        if "threshold" in request_info:
            try:
                threshold = validate_p_threshold(request_info["threshold"])
            except ValueError as exc:
                return json.dumps({"error": str(exc)}, allow_nan=False), 400
        else:
            threshold = DEFAULT_THRESHOLD

        membership = str(request_info.get("membership", "False")).lower() == "true"
        bonferroni = str(request_info.get("bonferroni", "False")).lower() == "true"

        # test enrichment of genes (if membership, p is bool array)
        p = geneset_engine.perform_geneset_hypergeometric_test(
            genes_for_test,
            membership=membership, 
            bonferroni=bonferroni
        )

        # generate return data
        return_list = geneset_engine.generate_geneset_return_data(
            p, 
            threshold=threshold
        )
        return json.dumps(return_list, allow_nan=False)

    except Exception:
        return json.dumps({"error": "Internal server error"}, allow_nan=False), 500


@geneset_enrichment_bp.route("geneset_to_genes", methods=['POST'])
def geneset_to_genes():
    """
    Endpoint for inverse geneset search, where a geneset is provided and a list of genes is returned
    
    Request:
        geneset (str): The name of the geneset to query
        
    Returns:
        JSON: List of genes in the specified geneset
    """
    try:
        request_info = request.get_json(silent=True)
        if not isinstance(request_info, dict) or "geneset" not in request_info:
            return json.dumps({"error": "Missing required parameter: geneset"}, allow_nan=False), 400
        
        # get genes in geneset
        geneset = request_info['geneset']
        if not isinstance(geneset, str) or not geneset.strip():
            return json.dumps({"error": "Parameter 'geneset' must be a non-empty string"}, allow_nan=False), 400
        geneset_genes = geneset_engine.get_geneset_genes(geneset)
        return json.dumps(geneset_genes, allow_nan=False)
    
    except ValueError as e:
        return json.dumps({"error": str(e)}, allow_nan=False), 404
    
    except Exception:
        return json.dumps({"error": "Internal server error"}, allow_nan=False), 500
