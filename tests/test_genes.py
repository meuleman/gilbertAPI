"""Unit tests for genes.py (/genes/fetch_genes): pytest tests/test_genes.py"""
import json
import os
import sys
import types

import pytest

HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(HERE, ".."))

if "constants" not in sys.modules:
    sys.modules["constants"] = types.SimpleNamespace(full_gene_path="/fake/genes.bed.bgz")
elif not hasattr(sys.modules["constants"], "full_gene_path"):
    sys.modules["constants"].full_gene_path = "/fake/genes.bed.bgz"

from flask import Flask  # noqa: E402
import genes  # noqa: E402


def _make_client():
    app = Flask(__name__)
    app.register_blueprint(genes.genes_bp, url_prefix="/genes")
    return app.test_client()


def test_clean_gene_name_normalizes_placeholders():
    assert genes._clean_gene_name("MITD1") == "MITD1"
    assert genes._clean_gene_name(" MRPL30 ") == "MRPL30"
    for missing in (None, "", "   ", "None", "none", "NULL", "null", "undefined", "NaN"):
        assert genes._clean_gene_name(missing) is None


def test_fetch_genes_normalizes_none_and_computes_in_gene(monkeypatch):
    # Matches real BioMart rows returned for chr2:99,161,426-99,181,352 (MITD1 locus)
    fake_rows = [
        [
            "chr2", "99149998", "99180058", "None", "ENSG00000273155", "1",
            "99154998", "99195298", "99149998", "99155998",
            "novel LIPT1-MRPL30 readthrough",
        ],
        [
            "chr2", "99155998", "99186058", "MITD1", "ENSG00000158411", "-1",
            "99161427", "99181058", "99180058", "99186058",
            "microtubule interacting and trafficking domain containing 1",
        ],
        [
            "chr2", "99176152", "99254666", "MRPL30", "ENSG00000185414", "1",
            "99181152", "99199561", "99176152", "99182152",
            "mitochondrial ribosomal protein L30",
        ],
        [
            "chr2", "99100000", "99200000", "DISTAL1", "ENSG00000999999", "1",
            "99105000", "99110000", "99100000", "99106000",
            "distal GREAT domain only",
        ],
    ]
    seen_queries = []

    def fake_tabix(query, path):
        seen_queries.append((query, path))
        return fake_rows

    monkeypatch.setattr(genes, "tabix_query", fake_tabix)
    client = _make_client()

    resp = client.post(
        "/genes/fetch_genes",
        json={"regions": [{"coordinates": "chr2:99161426-99181352"}]},
    )
    assert resp.status_code == 200
    payload = json.loads(resp.data)
    assert len(payload["genes"]) == 1
    rows = payload["genes"][0]
    assert [r["name"] for r in rows] == [None, "MITD1", "MRPL30", "DISTAL1"]
    assert [r["in_gene"] for r in rows] == [True, True, True, False]
    assert rows[0]["stable_ID"] == "ENSG00000273155"
    assert seen_queries == [("chr2:99161426-99181352", "/fake/genes.bed.bgz")]


def test_fetch_genes_hilbert_region_and_bad_requests(monkeypatch):
    monkeypatch.setattr(genes, "tabix_query", lambda query, path: [])
    client = _make_client()

    resp = client.post(
        "/genes/fetch_genes",
        json={"regions": [{"chromosome": "chr12", "order": 7, "i": 6985}]},
    )
    assert resp.status_code == 200
    assert json.loads(resp.data) == {"genes": [[]]}

    assert client.post("/genes/fetch_genes", json={}).status_code == 400
    assert client.post("/genes/fetch_genes", json={"regions": "chr1:1-10"}).status_code == 400
    assert client.post("/genes/fetch_genes", data="not json").status_code == 400
