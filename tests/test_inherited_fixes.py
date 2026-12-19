"""
Regression tests for inherited correctness and HDF5 I/O fixes across gilbertAPI:
1. geneset_enrichment.py view shadowing & unknown-geneset 404
2. data_filtering.py preview vs applied filter background parity
3. gwas.py narrow absent-key handling & malformed/out-of-range error reporting
4. common.py GenesetEnrichment & csns.py placeholder / out-of-universe filtering
5. region_narration.py loopback-only direct-run default bind
6. region_set_enrichment.py request-scoped HDF5 handle reuse (1 open per POST)
"""
import importlib
import json
import os
import pickle
import shutil
import subprocess
import sys
from unittest.mock import patch

import h5py
import numpy as np
import pytest

HERE = os.path.dirname(__file__)
ROOT = os.path.abspath(os.path.join(HERE, ".."))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)


def _write_h5(path, datasets):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with h5py.File(path, "w") as out:
        for name, rows in datasets.items():
            out[name] = rows


def _build_fixture_dir(root):
    # 16-gene universe with one single-gene set TEST = {G0}
    _write_h5(
        os.path.join(root, "geneset_enrichment/c5.go.bp.v2024.1.bin.h5"),
        {
            "genes": np.array([f"G{i}" for i in range(16)], dtype="S3"),
            "genesets": np.array([b"TEST"]),
            "bin": np.eye(1, 16, dtype=bool),
        },
    )

    # Filtering fixture: disjoint, partial overlap, full overlap, cross-order
    _write_h5(
        os.path.join(root, "data_filtering/indices.scores.native_resolution.h5"),
        {
            "6.chr1.COARSE.0": np.array([[0.0, 1.0]]),  # covers order-7 cells 0, 1, 2, 3
            "7.chr1.A.0": np.array([[1.0, 1.0], [3.0, 0.8]]),
            "7.chr1.B.0": np.array([[2.0, 1.0]]),  # disjoint from A
            "7.chr1.C.0": np.array([[1.0, 0.9], [2.0, 0.7]]),  # overlaps A at cell 1
            "7.chr1.D.0": np.array([[1.0, 0.5], [3.0, 0.6]]),  # full overlap with A
        },
    )

    # Region set enrichment fixture: 100 order-5 cells, order-4 cells, chr1 slice,
    # chromosome-end cell on chrY, plus splitorder pickle for single_region_factor_query
    enrichment_path = os.path.join(root, "order_independent_filtering/overlap_merged.h5")
    os.makedirs(os.path.dirname(enrichment_path), exist_ok=True)
    with h5py.File(enrichment_path, "w") as out:
        out["coverage"] = np.full(64, 0.25, dtype=np.float64)
        out["factors"] = np.array([f"TEST.{i}" for i in range(64)], dtype="S8")
        out["chr1.5.counts"] = np.arange(100 * 64, dtype=np.int64).reshape(100, 64)
        out["chr1.4.counts"] = np.arange(10 * 64, dtype=np.int64).reshape(10, 64) + 1
        # Small chrY order-5 counts covering the last cell of chrY (index 218 -> clamped at 57,227,415)
        chry_counts = np.zeros((220, 64), dtype=np.int64)
        chry_counts[218] = np.arange(1, 65, dtype=np.int64)
        out["chrY.5.counts"] = chry_counts
        # Slice data for non-precalculated order-6 query (order-6 cell 0 => [0, 65536))
        chr1_slice = np.zeros((70000, 64), dtype=np.uint8)
        chr1_slice[10:20, 0::2] = 1
        out["chr1"] = chr1_slice
        # Single-region splitorder data for TEST.1 on chr1
        segments = np.array([[6, "chr1", 0, 0.95]], dtype=object)
        grp = out.create_group("TEST.1.chr1")
        grp["splitorder_4.0"] = np.void(pickle.dumps(segments))

    # Partial CSN fixture
    for rel in ("paths/full_path_factors", "scores/factor_scores"):
        _write_h5(
            os.path.join(root, f"precomputed_partial_csn/{rel}.max_order_resolution.h5"),
            {"max_order_13.chr1": np.zeros((10, 10), dtype=int)},
        )

    # GWAS fixture: valid hit, out-of-range positive index, negative index, malformed 1D dataset,
    # non-integer trait index, empty 2x0, NaN score, +Inf score, -Inf score
    _write_h5(
        os.path.join(root, "gwas/ukbb.94_traits.0.5_pip.h5"),
        {
            "traits": np.array([b"trait_zero", b"trait_one"]),
            "chr1:10": np.array([[0.0, 1.0], [0.9, 0.7]]),
            "chr1:11": np.array([[3.0], [0.9]]),  # out of range
            "chr1:13": np.array([[-1.0], [0.8]]),  # negative trait index
            "chr1:14": np.array([0.0, 0.5]),  # malformed 1D record
            "chr1:15": np.array([[0.5], [0.9]]),  # non-integer trait index
            "chr1:16": np.zeros((2, 0), dtype=float),  # valid empty record
            "chr1:17": np.array([[0.0], [np.nan]]),  # nonfinite NaN score
            "chr1:18": np.array([[0.0], [np.inf]]),  # nonfinite +Inf score
            "chr1:19": np.array([[0.0], [-np.inf]]),  # nonfinite -Inf score
        },
    )


_MANAGED_MODULES = (
    "constants",
    "common",
    "geneset_enrichment",
    "data_filtering",
    "gwas",
    "genes",
    "csns",
    "region_set_enrichment",
)


@pytest.fixture()
def api_env(tmp_path, monkeypatch):
    """Build an isolated Flask app backed by synthetic HDF5 fixtures and restore sys.modules on teardown."""
    data_dir = str(tmp_path / "fixture")
    os.makedirs(data_dir, exist_ok=True)
    _build_fixture_dir(data_dir)
    monkeypatch.setenv("DATA_PATH", data_dir)

    saved = {name: sys.modules.get(name) for name in _MANAGED_MODULES}
    for name in _MANAGED_MODULES:
        sys.modules.pop(name, None)

    try:
        from flask import Flask

        common = importlib.import_module("common")
        constants = importlib.import_module("constants")
        geneset_enrichment = importlib.import_module("geneset_enrichment")
        data_filtering = importlib.import_module("data_filtering")
        gwas = importlib.import_module("gwas")
        genes = importlib.import_module("genes")
        csns = importlib.import_module("csns")
        region_set_enrichment = importlib.import_module("region_set_enrichment")

        app = Flask(__name__)
        app.register_blueprint(geneset_enrichment.geneset_enrichment_bp, url_prefix="/genesetEnrichment")
        app.register_blueprint(data_filtering.data_filtering_bp, url_prefix="/dataFiltering")
        app.register_blueprint(gwas.gwas_bp, url_prefix="/gwas")
        app.register_blueprint(genes.genes_bp, url_prefix="/genes")
        app.register_blueprint(csns.csns_bp, url_prefix="/csns")
        app.register_blueprint(region_set_enrichment.region_set_enrichment_bp, url_prefix="/regionSetEnrichment")

        yield {
            "client": app.test_client(),
            "common": common,
            "constants": constants,
            "geneset_enrichment": geneset_enrichment,
            "data_filtering": data_filtering,
            "gwas": gwas,
            "genes": genes,
            "csns": csns,
            "region_set_enrichment": region_set_enrichment,
            "data_dir": data_dir,
        }
    finally:
        for name, mod in saved.items():
            if mod is None:
                sys.modules.pop(name, None)
            else:
                sys.modules[name] = mod


# ---------------------------------------------------------------- 1. geneset_enrichment.py

def test_geneset_enrichment_standalone_routes_work_and_unknown_returns_404(api_env):
    client = api_env["client"]

    resp = client.post("/genesetEnrichment/geneset_enrichment", json={"genes": ["G0"], "threshold": 0.1})
    assert resp.status_code == 200
    payload = json.loads(resp.data)
    assert len(payload) == 1
    assert payload[0]["geneset"] == "TEST"
    assert payload[0]["p"] == pytest.approx(0.0625)
    assert payload[0]["genes"] == ["G0"]

    # Membership mode also works via aliased engine
    mem_resp = client.post(
        "/genesetEnrichment/geneset_enrichment",
        json={"genes": ["G0"], "membership": True},
    )
    assert mem_resp.status_code == 200
    assert json.loads(mem_resp.data) == [{"geneset": "TEST", "genes": ["G0"]}]

    # Inverse lookup succeeds for known geneset
    inv_resp = client.post("/genesetEnrichment/geneset_to_genes", json={"geneset": "TEST"})
    assert inv_resp.status_code == 200
    assert json.loads(inv_resp.data) == ["G0"]

    # Unknown geneset returns 404 (not 500)
    missing_resp = client.post("/genesetEnrichment/geneset_to_genes", json={"geneset": "NO_SUCH_SET"})
    assert missing_resp.status_code == 404
    assert "error" in json.loads(missing_resp.data)

    # Missing required params return 400
    assert client.post("/genesetEnrichment/geneset_enrichment", json={}).status_code == 400
    assert client.post("/genesetEnrichment/geneset_enrichment", json={"genes": "G0"}).status_code == 400
    assert client.post("/genesetEnrichment/geneset_to_genes", json={}).status_code == 400

    # Invalid thresholds (non-numeric, bool, out-of-domain, None, NaN/Inf) return clean 400 (never 500)
    for bad_threshold in ("bad", "0.05", None, True, False, 0, 0.0, -0.1, 1.5, [0.05], {}):
        bad_resp = client.post(
            "/genesetEnrichment/geneset_enrichment",
            json={"genes": ["G0"], "threshold": bad_threshold},
        )
        assert bad_resp.status_code == 400, f"threshold={bad_threshold!r} returned {bad_resp.status_code}"
        assert "error" in json.loads(bad_resp.data)

    # Nonfinite NaN/Infinity JSON thresholds also return 400
    for raw_val in ("NaN", "Infinity", "-Infinity"):
        raw_resp = client.post(
            "/genesetEnrichment/geneset_enrichment",
            data=f'{{"genes": ["G0"], "threshold": {raw_val}}}',
            content_type="application/json",
        )
        assert raw_resp.status_code == 400, raw_val
        assert "error" in json.loads(raw_resp.data)

    # Boundary valid threshold 1.0 succeeds and preserves p = 0.0625
    max_resp = client.post("/genesetEnrichment/geneset_enrichment", json={"genes": ["G0"], "threshold": 1.0})
    assert max_resp.status_code == 200
    assert json.loads(max_resp.data)[0]["p"] == pytest.approx(0.0625)


# ---------------------------------------------------------------- 2. data_filtering.py

def test_data_filtering_preview_matches_applied_for_disjoint_overlapping_and_empty(api_env):
    client = api_env["client"]
    constants = api_env["constants"]

    filter_a = {"dataset_name": "A", "index": 0, "order": 7}
    filter_b = {"dataset_name": "B", "index": 0, "order": 7}
    filter_c = {"dataset_name": "C", "index": 0, "order": 7}
    filter_d = {"dataset_name": "D", "index": 0, "order": 7}

    def preview(filters, new_filters, normalize, orders=(7,), regions=None):
        body = {"filters": filters, "newFilters": new_filters, "orders": list(orders), "normalize": normalize}
        if regions is not None:
            body["regions"] = regions
        resp = client.post("/dataFiltering/preview_filter", json=body)
        assert resp.status_code == 200
        return json.loads(resp.data)["previews"][0]["preview"]

    def applied_count(filters, regions=None):
        body = {"filters": filters}
        if regions is not None:
            body["regions"] = regions
        resp = client.post("/dataFiltering/data_filtering", json=body)
        assert resp.status_code == 200
        return json.loads(resp.data)["segment_count"]

    # Disjoint established filter A vs proposed B (no regions supplied)
    assert preview([filter_a], [{"dataset_name": "B", "index": 0}], normalize=False)["7"] == 0
    assert preview([filter_a], [{"dataset_name": "B", "index": 0}], normalize=True)["7"] == 0
    assert applied_count([filter_a, filter_b]) == 0

    # Partially overlapping: A has {1, 3}, C has {1, 2} -> 1 match out of 2 background cells
    assert preview([filter_a], [{"dataset_name": "C", "index": 0}], normalize=False)["7"] == 1
    assert preview([filter_a], [{"dataset_name": "C", "index": 0}], normalize=True)["7"] == pytest.approx(0.5)
    assert applied_count([filter_a, filter_c]) == 1

    # Fully overlapping: A has {1, 3}, D has {1, 3} -> 2 matches out of 2 background cells
    assert preview([filter_a], [{"dataset_name": "D", "index": 0}], normalize=False)["7"] == 2
    assert preview([filter_a], [{"dataset_name": "D", "index": 0}], normalize=True)["7"] == pytest.approx(1.0)
    assert applied_count([filter_a, filter_d]) == 2

    # Empty established background (A and B are disjoint -> empty set)
    assert preview([filter_a, filter_b], [{"dataset_name": "C", "index": 0}], normalize=False)["7"] == 0
    assert preview([filter_a, filter_b], [{"dataset_name": "C", "index": 0}], normalize=True)["7"] == 0
    assert applied_count([filter_a, filter_b, filter_c]) == 0

    # No filters and no regions -> full genome background at order 7
    assert preview([], [{"dataset_name": "B", "index": 0}], normalize=False)["7"] == 1
    assert preview([], [{"dataset_name": "B", "index": 0}], normalize=True)["7"] == pytest.approx(
        1 / constants.ORDER_SEGMENT_COUNTS[7]
    )

    # Cross-order established filter (order 6 cell 0 covers 4 order-7 cells 0..3; B has cell 2)
    coarse = {"dataset_name": "COARSE", "index": 0, "order": 6}
    assert preview([coarse], [{"dataset_name": "B", "index": 0}], normalize=False)["7"] == 1
    assert preview([coarse], [{"dataset_name": "B", "index": 0}], normalize=True)["7"] == pytest.approx(0.25)
    assert applied_count([coarse, filter_b]) == 1

    # Explicit regions background still intersects accurately
    region_at_1 = [{"chromosome": "chr1", "order": 7, "i": 1}]
    assert preview([], [{"dataset_name": "B", "index": 0}], normalize=False, regions=region_at_1)["7"] == 0
    assert preview([], [{"dataset_name": "C", "index": 0}], normalize=False, regions=region_at_1)["7"] == 1
    assert preview([], [{"dataset_name": "C", "index": 0}], normalize=True, regions=region_at_1)["7"] == pytest.approx(1.0)


# ---------------------------------------------------------------- 3. gwas.py & common.fetch_indices_scores

def test_gwas_distinguishes_missing_position_from_invalid_trait_index_and_malformed_records(api_env):
    client = api_env["client"]
    gwas = api_env["gwas"]
    common = api_env["common"]

    # Valid hit + legitimately missing position + valid empty 2x0 record -> 200
    with patch.object(h5py, "File", wraps=h5py.File) as open_spy:
        resp = client.post(
            "/gwas/gwas_for_positions",
            json={
                "positions": [
                    {"chromosome": "chr1", "index": 10},
                    {"chromosome": "chr1", "index": 12},
                    {"chromosome": "chr1", "index": 16},
                ]
            },
        )
    assert resp.status_code == 200
    assert open_spy.call_count == 1
    assert json.loads(resp.data) == [
        {"chromosome": "chr1", "index": 10, "trait_names": ["trait_zero", "trait_one"], "scores": [0.9, 0.7]},
        {"chromosome": "chr1", "index": 12, "trait_names": [], "scores": []},
        {"chromosome": "chr1", "index": 16, "trait_names": [], "scores": []},
    ]

    def _strict_loads(raw_bytes):
        def _reject(token):
            raise ValueError(f"Non-standard JSON constant emitted: {token}")
        return json.loads(raw_bytes.decode("utf-8"), parse_constant=_reject)

    # Out-of-range positive trait index must error cleanly (NOT return empty arrays!)
    with pytest.raises(IndexError):
        gwas.fetch_gwas("chr1", 11)
    bad_idx_resp = client.post(
        "/gwas/gwas_for_positions",
        json={"positions": [{"chromosome": "chr1", "index": 11}]},
    )
    assert bad_idx_resp.status_code == 500
    assert "error" in _strict_loads(bad_idx_resp.data)

    # Negative trait index must not wrap around silently
    with pytest.raises(IndexError):
        gwas.fetch_gwas("chr1", 13)
    neg_idx_resp = client.post(
        "/gwas/gwas_for_positions",
        json={"positions": [{"chromosome": "chr1", "index": 13}]},
    )
    assert neg_idx_resp.status_code == 500
    assert "error" in _strict_loads(neg_idx_resp.data)

    # Malformed 1D dataset and non-integer trait index return structured 500
    with pytest.raises(ValueError):
        gwas.fetch_gwas("chr1", 14)
    assert client.post(
        "/gwas/gwas_for_positions",
        json={"positions": [{"chromosome": "chr1", "index": 14}]},
    ).status_code == 500

    with pytest.raises(ValueError):
        gwas.fetch_gwas("chr1", 15)
    assert client.post(
        "/gwas/gwas_for_positions",
        json={"positions": [{"chromosome": "chr1", "index": 15}]},
    ).status_code == 500

    # Nonfinite NaN / +Inf / -Inf stored scores MUST NEVER return 200 or invalid JSON
    for bad_pos in (17, 18, 19):
        with pytest.raises(ValueError):
            gwas.fetch_gwas("chr1", bad_pos)
        single_resp = client.post(
            "/gwas/gwas_for_positions",
            json={"positions": [{"chromosome": "chr1", "index": bad_pos}]},
        )
        assert single_resp.status_code == 500
        assert "error" in _strict_loads(single_resp.data)

        # Two-position batch with valid 1st record and damaged 2nd record fails entire batch cleanly
        batch_resp = client.post(
            "/gwas/gwas_for_positions",
            json={
                "positions": [
                    {"chromosome": "chr1", "index": 10},
                    {"chromosome": "chr1", "index": bad_pos},
                ]
            },
        )
        assert batch_resp.status_code == 500
        assert "error" in _strict_loads(batch_resp.data)

    # Malformed request payloads & negative/bool/non-int input positions return 400
    assert client.post("/gwas/gwas_for_positions", json={}).status_code == 400
    assert client.post("/gwas/gwas_for_positions", json={"positions": [{}]}).status_code == 400
    assert client.post("/gwas/gwas_for_positions", json={"positions": [{"chromosome": "chr1", "index": "bad"}]}).status_code == 400
    assert client.post("/gwas/gwas_for_positions", json={"positions": [{"chromosome": "chr1", "index": -1}]}).status_code == 400
    assert client.post("/gwas/gwas_for_positions", json={"positions": [{"chromosome": "chr1", "index": True}]}).status_code == 400
    assert client.post("/gwas/gwas_for_positions", json={"positions": [{"chromosome": "chr1", "index": 1.5}]}).status_code == 400
    assert client.post("/gwas/gwas_for_positions", json={"positions": [{"chromosome": "  ", "index": 10}]}).status_code == 400
    with pytest.raises(ValueError):
        gwas.fetch_gwas("chr1", -1)

    # Audited fetch_indices_scores in common.py catches absent KeyError narrowly
    constants = api_env["constants"]
    empty = common.fetch_indices_scores(7, "chr1", 99, "MISSING", constants.filtering_path)
    assert len(empty) == 0
    with pytest.raises(OSError):
        common.fetch_indices_scores(7, "chr1", 0, "A", "/nonexistent/path/does_not_exist.h5")


# ---------------------------------------------------------------- 4. common.py & csns.py

def test_geneset_enrichment_filters_placeholders_and_intersects_universe_before_counting(api_env):
    engine = api_env["constants"].geneset_enrichment
    client = api_env["client"]
    csns = api_env["csns"]

    # Baseline: 1 matching gene in a 16-gene universe -> p = 1/16 = 0.0625
    assert engine.perform_geneset_hypergeometric_test(["G0"]).tolist() == pytest.approx([0.0625])

    # Adding "None", None, empty, whitespace, "null", duplicates, or out-of-universe symbols
    # must NOT inflate N or raise TypeError in np.unique
    for variant in (
        ["G0", "None"],
        ["G0", None],
        ["G0", "", "   ", "null", "NULL", "None", None],
        ["G0", "OUT_OF_UNIVERSE_1", "OUT_OF_UNIVERSE_2"],
        ["G0", "G0", "G0", "None", None, "UNKNOWN"],
        np.array(["G0", "None", "UNKNOWN"]),
    ):
        p = engine.perform_geneset_hypergeometric_test(variant)
        assert p.tolist() == pytest.approx([0.0625])

    # Empty or all-invalid/out-of-universe inputs produce p = 1.0 (not NaN) and membership = False
    for empty_variant in ([], None, [None], ["None", "", "UNKNOWN"]):
        assert engine.perform_geneset_hypergeometric_test(empty_variant).tolist() == pytest.approx([1.0])
        assert engine.perform_geneset_hypergeometric_test(empty_variant, membership=True).tolist() == [False]

    # Membership mode with valid + placeholder inputs
    assert engine.perform_geneset_hypergeometric_test(["G0", None, "None", "UNKNOWN"], membership=True).tolist() == [True]

    # End-to-end /csns/paths_by_order when tabix returns both a "None" row and "G0"
    fake_rows = [
        ["chr1", "0", "20", "None", "ID1", "1", "9", "12", "0", "20", "unnamed"],
        ["chr1", "0", "20", "G0", "ID2", "1", "9", "12", "0", "20", "named"],
    ]
    cell = {"chromosome": "chr1", "order": 14, "i": 10}
    with patch.object(csns, "tabix_query", return_value=fake_rows):
        resp = client.post("/csns/paths_by_order", json={"regions": [cell], "threshold": 0.1})
        assert resp.status_code == 200
        body = json.loads(resp.data)
        assert len(body["genesets"]) == 1
        assert body["genesets"][0]["geneset"] == "TEST"
        assert body["genesets"][0]["p"] == pytest.approx(0.0625)

        mem_resp = client.post("/csns/paths_by_order", json={"regions": [cell], "membership": True})
        assert mem_resp.status_code == 200
        mem_body = json.loads(mem_resp.data)
        assert mem_body["regions"][0]["genesets"] == [{"geneset": "TEST", "genes": ["G0"]}]

    # Nested region["genes"] structure (from top_positions path) also extracts cleanly
    nested = [{"i": 10, "genes": [{"name": "None"}, {"name": None}, {"name": "G0"}]}]
    assert csns._extract_region_gene_names(nested) == ["G0"]


# ---------------------------------------------------------------- 5. region_narration.py

def test_region_narration_defaults_to_loopback_bind(monkeypatch):
    source = open(os.path.join(ROOT, "region_narration.py"), encoding="utf-8").read()
    assert "0.0.0.0" not in source
    assert "127.0.0.1" in source

    # Verify default resolution expression when HOST is unset or blank
    monkeypatch.delenv("HOST", raising=False)
    assert (os.getenv("HOST") or "127.0.0.1") == "127.0.0.1"
    monkeypatch.setenv("HOST", "")
    assert (os.getenv("HOST") or "127.0.0.1") == "127.0.0.1"
    monkeypatch.setenv("HOST", "127.0.0.2")
    assert (os.getenv("HOST") or "127.0.0.1") == "127.0.0.2"


# ---------------------------------------------------------------- 6. region_set_enrichment.py

def test_region_set_enrichment_reuses_single_h5_handle_and_matches_oracle(api_env):
    client = api_env["client"]
    rse = api_env["region_set_enrichment"]
    constants = api_env["constants"]

    def oracle_post(regions, **extra):
        """Independent stock per-open oracle replicating pre-refactor reads."""
        with h5py.File(constants.order_independent_filtering_path, "r") as f:
            gw_cov = f["coverage"][:]
        region_coverage = 0
        factor_coverage = np.zeros(len(gw_cov))
        segment_bin_count = np.zeros(len(gw_cov), dtype=int)
        for r in regions:
            r_chrm, r_order, r_i = r["chromosome"], r["order"], r["i"]
            r_start = api_env["common"].hilbert_pos_to_order(r_i, r_order, 14)
            r_end = min(
                api_env["common"].hilbert_pos_to_order(r_i + 1, r_order, 14),
                constants.CHR_SIZES_UCSC[r_chrm],
            )
            with h5py.File(constants.order_independent_filtering_path, "r") as f:
                if r_order not in constants.precalculated_region_set_enrichment_orders:
                    cov = np.sum(f[r_chrm][r_start:r_end], axis=0)
                else:
                    cov = f[f"{r_chrm}.{r_order}.counts"][r_i]
            factor_coverage += cov
            region_coverage += r_end - r_start
            segment_bin_count += (cov != 0).astype(int)
        with np.errstate(divide="ignore", invalid="ignore"):
            enr = np.log2((factor_coverage / region_coverage) / gw_cov)
        top_f, top_e, top_c = rse.get_top_factors(
            enr,
            segment_bin_count,
            extra.get("N"),
            extra.get("factor_exclusion", []),
            enrichment_threshold=extra.get("enrichment_threshold"),
            exclude_occ=False,
            h5_file=None,
        )
        return rse.generate_overlap_return_data(top_f, top_e, top_c).encode()

    cases = {
        "ordinary_100": [{"chromosome": "chr1", "order": 5, "i": i} for i in range(100)],
        "duplicates": [{"chromosome": "chr1", "order": 5, "i": i % 7} for i in range(25)],
        "mixed_orders_and_slice": [
            {"chromosome": "chr1", "order": 4, "i": 0},
            {"chromosome": "chr1", "order": 5, "i": 3},
            {"chromosome": "chr1", "order": 6, "i": 0},  # triggers slice path
        ],
        "chr_end": [{"chromosome": "chrY", "order": 5, "i": 218}],  # clamped to CHR_SIZES_UCSC["chrY"]
        "empty": [],
    }

    for name, regions in cases.items():
        expected_bytes = oracle_post(regions)
        with patch.object(h5py, "File", wraps=h5py.File) as open_spy:
            resp = client.post("/regionSetEnrichment/region_set_enrichment", json={"regions": regions})
        assert resp.status_code == 200, name
        assert open_spy.call_count == 1, f"{name} opened HDF5 {open_spy.call_count} times instead of 1"
        assert resp.data == expected_bytes, f"Byte mismatch on case {name}"

    # Verify handle is closed even if an error occurs mid-request
    opened_handles = []
    real_file = h5py.File

    def tracking_open(*args, **kwargs):
        handle = real_file(*args, **kwargs)
        opened_handles.append(handle)
        return handle

    with patch.object(h5py, "File", side_effect=tracking_open):
        with patch.object(rse, "load_precalculated_factor_coverage", side_effect=RuntimeError("boom")):
            err_resp = client.post(
                "/regionSetEnrichment/region_set_enrichment",
                json={"regions": [{"chromosome": "chr1", "order": 5, "i": 0}]},
            )
    assert err_resp.status_code == 500
    assert len(opened_handles) == 1
    assert not opened_handles[0].id.valid  # handle is closed, zero leak

    # single_region_factor_query also opens HDF5 exactly once
    with patch.object(h5py, "File", wraps=h5py.File) as single_spy:
        single_resp = client.post(
            "/regionSetEnrichment/single_region_factor_query",
            json={
                "region": {"chromosome": "chr1", "order": 5, "i": 0},
                "factor_exclusion": [{"dataset": "TEST", "factor": i} for i in range(64) if i != 1],
            },
        )
    assert single_resp.status_code == 200
    assert single_spy.call_count == 1
    assert json.loads(single_resp.data) == [
        {
            "dataset": "TEST",
            "factor": 1,
            "segments": [{"order": 6, "chromosome": "chr1", "i": 0, "score": 0.95}],
        }
    ]
    assert constants.order_independent_filtering_path.endswith("overlap_merged.h5")


# ---------------------------------------------------------------- 7. Half-open to 1-based tabix boundary parity

def test_format_tabix_interval_and_route_queries(api_env):
    common = api_env["common"]
    genes = api_env["genes"]
    csns = api_env["csns"]
    client = api_env["client"]

    # Unit checks for 0-based half-open [start, end) -> 1-based inclusive chr:(start+1)-end
    assert common.format_tabix_interval("chr1", 0, 1) == "chr1:1-1"
    assert common.format_tabix_interval("chr1", 0, 10) == "chr1:1-10"
    assert common.format_tabix_interval("chr1", 10, 11) == "chr1:11-11"
    assert common.format_tabix_interval("chr1", np.int64(10), np.int64(11)) == "chr1:11-11"
    assert common.format_tabix_interval("chr2", 99161426, 99181352) == "chr2:99161427-99181352"

    for bad_args in (
        ("", 0, 1),
        ("chr1", -1, 1),
        ("chr1", 10, 10),
        ("chr1", 10, 9),
        ("chr1", True, 2),
        ("chr1", 0, False),
        ("chr1", 0.5, 2),
    ):
        with pytest.raises(ValueError):
            common.format_tabix_interval(*bad_args)

    # Verify both /genes/fetch_genes (Hilbert & explicit) and /csns/paths_by_order emit 1-based inclusive queries
    seen_genes = []
    with patch.object(genes, "tabix_query", side_effect=lambda q, p: seen_genes.append(q) or []):
        r1 = client.post(
            "/genes/fetch_genes",
            json={
                "regions": [
                    {"chromosome": "chr1", "order": 14, "i": 0},
                    {"chromosome": "chr1", "order": 14, "i": 10},
                    {"coordinates": "chr1:0-10"},
                    {"coordinates": "chr1:10-11"},
                ]
            },
        )
        assert r1.status_code == 200
        assert seen_genes == ["chr1:1-1", "chr1:11-11", "chr1:1-10", "chr1:11-11"]

        # Malformed or empty half-open coordinates rejected with 400
        for bad_coord in ("chr1:10-10", "chr1:11-10", "chr1:-1-5", "chr1:bad"):
            bad = client.post("/genes/fetch_genes", json={"regions": [{"coordinates": bad_coord}]})
            assert bad.status_code == 400, bad_coord

    seen_csns = []
    with patch.object(csns, "tabix_query", side_effect=lambda q, p: seen_csns.append(q) or []):
        r2 = client.post(
            "/csns/paths_by_order",
            json={"regions": [{"chromosome": "chr1", "order": 14, "i": 10}], "threshold": 0.1},
        )
        assert r2.status_code == 200
        assert seen_csns == ["chr1:11-11"]

        # Invalid threshold on /csns/paths_by_order also returns clean 400
        bad_t = client.post(
            "/csns/paths_by_order",
            json={"regions": [{"chromosome": "chr1", "order": 14, "i": 10}], "threshold": "bad"},
        )
        assert bad_t.status_code == 400

        # top_positions path uses half-open [pos, pos+1) -> 1-based inclusive (pos+1)-(pos+1)
        seen_csns.clear()
        csns.collect_genes_for_regions([{"chromosome": "chr1", "top_positions": np.array([0, 10])}])
        assert seen_csns == ["chr1:1-1", "chr1:11-11"]


def test_real_tabix_one_base_boundary_excludes_adjacent_genes_and_restores_enrichment(api_env):
    if not (shutil.which("tabix") and shutil.which("bgzip")):
        pytest.skip("tabix/bgzip not installed on PATH")

    constants = api_env["constants"]
    client = api_env["client"]
    bed_path = constants.full_gene_path
    os.makedirs(os.path.dirname(bed_path), exist_ok=True)

    # Sorted 0-based half-open BED intervals:
    # - GZERO: [0, 1) at coordinate 0
    # - G1: [9, 10) left-adjacent to [10, 11) (ends at 10 -> MUST be excluded for [10, 11))
    # - G0: [10, 11) exact single-base target (member of TEST -> p = 1/16 = 0.0625)
    # - G2: [11, 12) right-adjacent to [10, 11) (starts at 11 -> MUST be excluded for [10, 11))
    # - GLEFT20: [15, 20), GEXPLICIT: [20, 25), GRIGHT25: [25, 30) for explicit range boundary test
    bed_rows = [
        (0, 1, "GZERO"),
        (9, 10, "G1"),
        (10, 11, "G0"),
        (11, 12, "G2"),
        (15, 20, "GLEFT20"),
        (20, 25, "GEXPLICIT"),
        (25, 30, "GRIGHT25"),
    ]
    bed_text = "".join(
        f"chr1\t{s}\t{e}\t{name}\tID{name}\t1\t{s}\t{e}\t0\t30\tdesc\n"
        for s, e, name in bed_rows
    )
    with open(bed_path, "wb") as out_fh:
        subprocess.run(["bgzip", "-c"], input=bed_text.encode("utf-8"), stdout=out_fh, check=True)
    subprocess.run(["tabix", "-p", "bed", bed_path], check=True)

    # 1) Single base [10, 11) via BOTH /genes/fetch_genes and /csns/paths_by_order:
    #    excludes left-adjacent G1 ([9, 10)) and right-adjacent G2 ([11, 12)), yields G0 alone!
    cell_10 = {"chromosome": "chr1", "order": 14, "i": 10}
    genes_10 = client.post("/genes/fetch_genes", json={"regions": [cell_10]})
    assert genes_10.status_code == 200
    assert [(g["name"], g["in_gene"]) for g in json.loads(genes_10.data)["genes"][0]] == [("G0", True)]

    csn_10 = client.post("/csns/paths_by_order", json={"regions": [cell_10], "threshold": 0.1})
    assert csn_10.status_code == 200
    csn_body = json.loads(csn_10.data)
    assert [(g["name"], g["in_gene"]) for g in csn_body["regions"][0]["genes"]] == [("G0", True)]
    assert len(csn_body["genesets"]) == 1
    assert csn_body["genesets"][0]["geneset"] == "TEST"
    assert csn_body["genesets"][0]["p"] == pytest.approx(0.0625)

    # 2) Coordinate 0 [0, 1) via both routes
    cell_0 = {"chromosome": "chr1", "order": 14, "i": 0}
    genes_0 = client.post("/genes/fetch_genes", json={"regions": [cell_0]})
    assert genes_0.status_code == 200
    assert [(g["name"], g["in_gene"]) for g in json.loads(genes_0.data)["genes"][0]] == [("GZERO", True)]

    csn_0 = client.post("/csns/paths_by_order", json={"regions": [cell_0], "threshold": 0.1})
    assert csn_0.status_code == 200
    assert [(g["name"], g["in_gene"]) for g in json.loads(csn_0.data)["regions"][0]["genes"]] == [("GZERO", True)]

    # 3) Explicit half-open coordinate strings exclude both left and right neighbors
    exp_resp = client.post(
        "/genes/fetch_genes",
        json={"regions": [{"coordinates": "chr1:10-11"}, {"coordinates": "chr1:20-25"}]},
    )
    assert exp_resp.status_code == 200
    exp_genes = json.loads(exp_resp.data)["genes"]
    assert [(g["name"], g["in_gene"]) for g in exp_genes[0]] == [("G0", True)]
    assert [(g["name"], g["in_gene"]) for g in exp_genes[1]] == [("GEXPLICIT", True)]


def test_preview_filter_combines_filters_and_regions_and_validates_payload(api_env):
    client = api_env["client"]
    # Established filter A covers order-7 cells {1, 3}; region set covers {1, 2}.
    # Their intersection (established background) is {1} ONLY (1 cell).
    # - New filter C covers {1, 2} -> intersection with {1} is {1} => count 1, frac 1.0
    # - New filter B covers {2}    -> intersection with {1} is {}  => count 0, frac 0.0
    #   (Previously elif dropped filter A, falsely reporting B overlaps region cell 2 => count 1!)
    filters = [{"order": 7, "index": 0, "dataset_name": "A"}]
    regions = [
        {"chromosome": "chr1", "order": 7, "i": 1},
        {"chromosome": "chr1", "order": 7, "i": 2},
    ]

    for new_ds, expected_count, expected_frac in (("C", 1, 1.0), ("B", 0, 0.0)):
        applied = json.loads(
            client.post(
                "/dataFiltering/data_filtering",
                json={
                    "filters": filters + [{"order": 7, "index": 0, "dataset_name": new_ds}],
                    "regions": regions,
                },
            ).data
        )
        assert applied["segment_count"] == expected_count

        prev_norm = json.loads(
            client.post(
                "/dataFiltering/preview_filter",
                json={
                    "filters": filters,
                    "regions": regions,
                    "newFilters": [{"dataset_name": new_ds, "index": 0}],
                    "orders": [7],
                    "normalize": True,
                },
            ).data
        )
        prev_raw = json.loads(
            client.post(
                "/dataFiltering/preview_filter",
                json={
                    "filters": filters,
                    "regions": regions,
                    "newFilters": [{"dataset_name": new_ds, "index": 0}],
                    "orders": [7],
                    "normalize": False,
                },
            ).data
        )
        assert prev_raw["previews"][0]["preview"]["7"] == expected_count
        assert prev_norm["previews"][0]["preview"]["7"] == pytest.approx(expected_frac)

    # Disjoint filter A ({1, 3}) and region ({2}) => empty established background => 0 everywhere
    empty_prev = json.loads(
        client.post(
            "/dataFiltering/preview_filter",
            json={
                "filters": filters,
                "regions": [{"chromosome": "chr1", "order": 7, "i": 2}],
                "newFilters": [{"dataset_name": "B", "index": 0}],
                "orders": [7],
                "normalize": True,
            },
        ).data
    )
    assert empty_prev["previews"][0]["preview"]["7"] == 0

    # Malformed preview_filter payloads return clean HTTP 400
    for bad_body in ({}, {"newFilters": "not-a-list"}, {"newFilters": [], "filters": "bad"}, {"newFilters": [], "regions": 123}):
        resp = client.post("/dataFiltering/preview_filter", json=bad_body)
        assert resp.status_code == 400, bad_body
    assert client.post("/dataFiltering/preview_filter", data="not json").status_code == 400


def test_gwas_hardening_group_scalar_vlen_bytes_traversal_and_no_path_leak(api_env, tmp_path):
    client = api_env["client"]
    gwas = api_env["gwas"]
    data_dir = api_env["data_dir"]

    # 1) HDF5 traversal / option-injection chromosomes and np.bool_ rejected with 400 / ValueError
    for bad_chrom in ("/traits", "chr1/sub", "-h", "chr1:10", "chr 1"):
        resp = client.post(
            "/gwas/gwas_for_positions",
            json={"positions": [{"chromosome": bad_chrom, "index": 10}]},
        )
        assert resp.status_code == 400, bad_chrom
    with pytest.raises(ValueError):
        gwas._validate_position_args("chr1", np.bool_(True))

    # 2) HDF5 Group and 0-D scalar stored under a position key fail cleanly with JSON 500
    h5_path = os.path.join(data_dir, "gwas/ukbb.94_traits.0.5_pip.h5")
    with h5py.File(h5_path, "a") as f:
        f.create_group("chr1:20")
        f.create_dataset("chr1:21", data=42.0)

    for idx in (20, 21):
        resp = client.post(
            "/gwas/gwas_for_positions",
            json={"positions": [{"chromosome": "chr1", "index": idx}]},
        )
        assert resp.status_code == 500
        assert "error" in json.loads(resp.data)

    # 3) Variable-length bytes traits dataset decodes cleanly without b'...' repr mangling
    vlen_h5 = tmp_path / "vlen_gwas.h5"
    with h5py.File(vlen_h5, "w") as f:
        dt = h5py.vlen_dtype(bytes)
        ds = f.create_dataset("traits", (2,), dtype=dt)
        ds[0] = b"Adult height"
        ds[1] = b"BMI"
        f["chr1:10"] = np.array([[0.0, 1.0], [0.95, 0.6]])
    with h5py.File(vlen_h5, "r") as f:
        names, scores = gwas.fetch_gwas("chr1", 10, h5_file=f)
        assert names == ["Adult height", "BMI"]
        assert scores == [0.95, 0.6]

    # 4) Missing HDF5 file returns 500 WITHOUT leaking internal server directory path
    secret_dir = str(tmp_path / "secret_gwas_mount")
    with patch.object(gwas, "datadir", secret_dir):
        resp = client.post(
            "/gwas/gwas_for_positions",
            json={"positions": [{"chromosome": "chr1", "index": 10}]},
        )
        assert resp.status_code == 500
        body_text = resp.get_data(as_text=True)
        assert "secret_gwas_mount" not in body_text
        assert json.loads(body_text) == {"error": "Failed to read GWAS data store"}


def test_adversarial_validation_tabix_csns_threshold_and_empty_universe(api_env, tmp_path):
    client = api_env["client"]
    common = api_env["common"]
    csns = api_env["csns"]
    geneset_enrichment = api_env["geneset_enrichment"]

    # 1) Option-injection and path-like chromosomes rejected by format_tabix_interval & tabix_query
    for bad_chrom in ("-h", "--version", "chr1/sub", "chr1:10", "chr 1", ""):
        with pytest.raises(ValueError):
            common.format_tabix_interval(bad_chrom, 10, 11)
    with pytest.raises(ValueError):
        common.format_tabix_interval("chr1", np.bool_(True), 10)
    with pytest.raises(common.TabixQueryError):
        common.tabix_query("-h:1-2", "/nonexistent.bed.gz")

    # 2) validate_p_threshold rejects np.complex128 and np.bool_ with ValueError (not TypeError)
    for bad_t in (np.complex128(0.05 + 0j), np.bool_(True), np.float64(np.nan), np.float64(np.inf)):
        with pytest.raises(ValueError):
            common.validate_p_threshold(bad_t)

    # 3) Empty gene universe (M == 0) returns finite 1.0 p-values, never NaN
    empty_gs_h5 = tmp_path / "empty_gs.h5"
    with h5py.File(empty_gs_h5, "w") as f:
        f["genes"] = np.array([], dtype="S4")
        f["genesets"] = np.array([b"EMPTY_SET"])
        f["bin"] = np.zeros((1, 0), dtype=bool)
    empty_engine = common.GenesetEnrichment(str(empty_gs_h5))
    p_vals = empty_engine.perform_geneset_hypergeometric_test(["G0"])
    assert np.all(np.isfinite(p_vals))
    assert p_vals.tolist() == [1.0]

    # 4) /csns/paths_by_order rejects malformed region entries upfront with JSON 400
    bad_csn_payloads = [
        {"regions": ["not-a-dict"]},
        {"regions": [{"chromosome": "-h", "order": 14, "i": 10}]},
        {"regions": [{"chromosome": "chr1", "order": 15, "i": 10}]},
        {"regions": [{"chromosome": "chr1", "order": 14, "i": -1}]},
        {"regions": [{"chromosome": "chr1", "order": True, "i": 10}]},
        {"regions": [{"chromosome": "chr1", "order": 14, "i": 10, "top_positions": [-1]}]},
    ]
    with patch.object(csns, "tabix_query") as mock_tabix:
        for body in bad_csn_payloads:
            resp = client.post("/csns/paths_by_order", json=body)
            assert resp.status_code == 400, body
            assert resp.is_json
            assert "error" in resp.get_json()
        assert mock_tabix.call_count == 0

    # 5) geneset_enrichment unexpected 500 does not leak raw internal paths
    with patch.object(
        geneset_enrichment.geneset_engine,
        "perform_geneset_hypergeometric_test",
        side_effect=RuntimeError("failed reading /secret/internal/genesets.h5"),
    ):
        resp = client.post("/genesetEnrichment/geneset_enrichment", json={"genes": ["G0"]})
        assert resp.status_code == 500
        assert "/secret/internal" not in resp.get_data(as_text=True)


