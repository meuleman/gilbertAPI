"""Unit and subprocess tests for genes.py (/genes/fetch_genes) and csns.py (/csns/paths_by_order)."""
import json
import os
import stat
import subprocess
import sys
import types

import h5py
import numpy as np
import pytest

HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(HERE, ".."))

if "constants" not in sys.modules:
    sys.modules["constants"] = types.SimpleNamespace(
        full_gene_path="/secret/server/path/genes.bed.bgz",
        partial_csn_dir="/secret/server/path/partial_csn",
        geneset_enrichment=None,
    )
else:
    if not hasattr(sys.modules["constants"], "full_gene_path"):
        sys.modules["constants"].full_gene_path = "/secret/server/path/genes.bed.bgz"
    if not hasattr(sys.modules["constants"], "partial_csn_dir"):
        sys.modules["constants"].partial_csn_dir = "/secret/server/path/partial_csn"
    if not hasattr(sys.modules["constants"], "geneset_enrichment"):
        sys.modules["constants"].geneset_enrichment = None

from flask import Flask  # noqa: E402
import common  # noqa: E402
import csns  # noqa: E402
import genes  # noqa: E402


def _make_client():
    app = Flask(__name__)
    app.register_blueprint(genes.genes_bp, url_prefix="/genes")
    app.register_blueprint(csns.csns_bp, url_prefix="/csns")
    return app.test_client()


def _install_fake_tabix(tmp_path, monkeypatch, script_body):
    """Install a real executable Python child script as common.TABIX_BIN and track Popen calls."""
    script = tmp_path / "fake_tabix.py"
    script.write_text(f"#!{sys.executable}\n{script_body}\n", encoding="utf-8")
    script.chmod(script.stat().st_mode | stat.S_IXUSR)

    spawned = []
    real_popen = subprocess.Popen

    def tracking_popen(*args, **kwargs):
        proc = real_popen(*args, **kwargs)
        spawned.append(proc)
        return proc

    monkeypatch.setattr(common, "TABIX_BIN", str(script))
    monkeypatch.setattr(common, "Popen", tracking_popen)
    return spawned


def _assert_all_reaped(spawned):
    assert len(spawned) >= 1
    for proc in spawned:
        assert proc.returncode is not None, f"Child pid={proc.pid} was not reaped"
        # Waitpid would raise ChildProcessError if already reaped; poll() returns exit status immediately.
        assert proc.poll() == proc.returncode
        stat_path = f"/proc/{proc.pid}/stat"
        if os.path.exists(stat_path):
            content = open(stat_path, encoding="utf-8").read()
            state = content.rsplit(")", 1)[1].strip().split()[0]
            assert state != "Z", f"Child pid={proc.pid} is a zombie"


@pytest.fixture
def csn_fixtures(tmp_path, monkeypatch):
    """Provision tiny HDF5 fixtures so /csns/paths_by_order runs end-to-end without DATA_PATH."""
    paths_h5 = tmp_path / "full_path_factors.max_order_resolution.h5"
    scores_h5 = tmp_path / "factor_scores.max_order_resolution.h5"
    gs_h5 = tmp_path / "genesets.h5"

    for h5_path in (paths_h5, scores_h5):
        with h5py.File(h5_path, "w") as f:
            f["max_order_13.chr1"] = np.zeros((16, 4), dtype=np.int32)
            f["max_order_13.chr2"] = np.zeros((16, 4), dtype=np.int32)

    with h5py.File(gs_h5, "w") as f:
        f["genes"] = np.array([f"G{i}" for i in range(16)], dtype="S4")
        f["genesets"] = np.array([b"TEST_SET"])
        f["bin"] = np.eye(1, 16, dtype=bool)

    engine = common.GenesetEnrichment(str(gs_h5))
    monkeypatch.setattr(csns, "geneset_enrichment", engine)
    monkeypatch.setattr(
        csns.collect_partial_paths_and_scores,
        "__defaults__",
        ("factor", str(paths_h5), str(scores_h5), 13),
    )
    return tmp_path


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
    assert seen_queries == [("chr2:99161427-99181352", genes.full_gene_path)]


def test_fetch_genes_hilbert_region_and_bad_requests(monkeypatch):
    spawned = []
    monkeypatch.setattr(genes, "tabix_query", lambda query, path: spawned.append(query) or [])
    client = _make_client()

    resp = client.post(
        "/genes/fetch_genes",
        json={"regions": [{"chromosome": "chr12", "order": 7, "i": 6985}]},
    )
    assert resp.status_code == 200
    assert json.loads(resp.data) == {"genes": [[]]}
    assert len(spawned) == 1

    # Malformed top-level containers
    assert client.post("/genes/fetch_genes", json={}).status_code == 400
    assert client.post("/genes/fetch_genes", json={"regions": None}).status_code == 400
    assert client.post("/genes/fetch_genes", json={"regions": "chr1:1-10"}).status_code == 400
    assert client.post("/genes/fetch_genes", data="not json").status_code == 400

    # Malformed individual region entries must return indexed 400 BEFORE launching children
    spawned.clear()
    bad_payloads = [
        {"regions": [{}]},
        {"regions": [None]},
        {"regions": [{"coordinates": "chr1"}]},
        {"regions": [{"coordinates": "chr1:100"}]},
        {"regions": [{"coordinates": "chr1:200-100"}]},
        {"regions": [{"coordinates": "chr1:100-100"}]},
        {"regions": [{"coordinates": "-h:10-20"}]},
        {"regions": [{"coordinates": "chr1/bad:10-20"}]},
        {"regions": [{"coordinates": 12345}]},
        {"regions": [{"chromosome": "chr1", "order": 7}]},
        {"regions": [{"chromosome": "", "order": 7, "i": 0}]},
        {"regions": [{"chromosome": "chr1", "order": True, "i": 0}]},
        {"regions": [{"chromosome": "chr1", "order": 15, "i": 0}]},
        {"regions": [{"chromosome": "chr1", "order": 7, "i": -1}]},
        {"regions": [{"chromosome": "chr1", "order": 7, "i": "bad"}]},
        # Valid first entry followed by malformed second entry: still ZERO children spawned
        {"regions": [{"chromosome": "chr1", "order": 14, "i": 10}, {}]},
    ]
    for body in bad_payloads:
        bad_resp = client.post("/genes/fetch_genes", json=body)
        assert bad_resp.status_code == 400, body
        err_msg = json.loads(bad_resp.data)["error"]
        expected_idx = len(body["regions"]) - 1
        assert f"index {expected_idx}" in err_msg, (body, err_msg)
    assert spawned == [], "No tabix subprocesses should launch on malformed region entries"


def test_real_subprocess_normal_rows_and_none_name(tmp_path, monkeypatch, csn_fixtures):
    spawned = _install_fake_tabix(
        tmp_path,
        monkeypatch,
        """
import sys
sys.stdout.write("chr1\\t0\\t20\\tNone\\tENSG0001\\t1\\t5\\t15\\t0\\t20\\treadthrough\\n")
sys.stdout.write("chr1\\t0\\t20\\tG0\\tENSG0002\\t-1\\t9\\t12\\t0\\t20\\tnormal gene\\n")
sys.exit(0)
""",
    )
    client = _make_client()
    cell = {"chromosome": "chr1", "order": 14, "i": 10}

    genes_resp = client.post("/genes/fetch_genes", json={"regions": [cell]})
    assert genes_resp.status_code == 200
    rows = json.loads(genes_resp.data)["genes"][0]
    assert [r["name"] for r in rows] == [None, "G0"]
    assert [r["description"] for r in rows] == ["readthrough", "normal gene"]

    csn_resp = client.post("/csns/paths_by_order", json={"regions": [cell], "threshold": 1.0})
    assert csn_resp.status_code == 200
    csn_body = json.loads(csn_resp.data)
    assert [g["stable_ID"] for g in csn_body["regions"][0]["genes"]] == ["ENSG0001", "ENSG0002"]
    _assert_all_reaped(spawned)


def test_real_subprocess_genuinely_empty_cell(tmp_path, monkeypatch, csn_fixtures):
    spawned = _install_fake_tabix(tmp_path, monkeypatch, "import sys\nsys.exit(0)\n")
    client = _make_client()
    cell = {"chromosome": "chr1", "order": 14, "i": 5}

    genes_resp = client.post("/genes/fetch_genes", json={"regions": [cell]})
    assert genes_resp.status_code == 200
    assert json.loads(genes_resp.data) == {"genes": [[]]}

    csn_resp = client.post("/csns/paths_by_order", json={"regions": [cell], "threshold": 0.1})
    assert csn_resp.status_code == 200
    csn_body = json.loads(csn_resp.data)
    assert csn_body["regions"][0]["genes"] == []
    _assert_all_reaped(spawned)


def test_real_subprocess_empty_trailing_description(tmp_path, monkeypatch, csn_fixtures):
    # Trailing tab before newline represents an empty description (column 11)
    spawned = _install_fake_tabix(
        tmp_path,
        monkeypatch,
        """
import sys
sys.stdout.write("chr1\\t0\\t20\\tG0\\tENSG0002\\t1\\t9\\t12\\t0\\t20\\t\\r\\n")
sys.exit(0)
""",
    )
    client = _make_client()
    cell = {"chromosome": "chr1", "order": 14, "i": 10}

    genes_resp = client.post("/genes/fetch_genes", json={"regions": [cell]})
    assert genes_resp.status_code == 200
    rows = json.loads(genes_resp.data)["genes"][0]
    assert len(rows) == 1
    assert rows[0]["name"] == "G0"
    assert rows[0]["description"] == ""

    csn_resp = client.post("/csns/paths_by_order", json={"regions": [cell], "threshold": 0.1})
    assert csn_resp.status_code == 200
    csn_rows = json.loads(csn_resp.data)["regions"][0]["genes"]
    assert len(csn_rows) == 1
    assert csn_rows[0]["description"] == ""
    _assert_all_reaped(spawned)


def test_real_subprocess_nonzero_exit_before_stdout(tmp_path, monkeypatch, csn_fixtures):
    spawned = _install_fake_tabix(
        tmp_path,
        monkeypatch,
        """
import sys
sys.stderr.write("[E::hts_open] fail to open /secret/server/path/genes.bed.bgz.tbi\\n")
sys.exit(1)
""",
    )
    client = _make_client()
    cell = {"chromosome": "chr1", "order": 14, "i": 10}

    with pytest.raises(common.TabixQueryError) as exc_info:
        common.tabix_query("chr1:10-11", "/secret/server/path/genes.bed.bgz")
    assert exc_info.value.returncode == 1
    assert "/secret/server/path" not in str(exc_info.value)

    for route in ("/genes/fetch_genes", "/csns/paths_by_order"):
        resp = client.post(route, json={"regions": [cell]})
        assert resp.status_code == 503, route
        body = json.loads(resp.data)
        assert "error" in body
        assert "/secret/server/path" not in resp.get_data(as_text=True)
    _assert_all_reaped(spawned)


def test_real_subprocess_nonzero_exit_after_partial_row_and_large_stderr(
    tmp_path, monkeypatch, csn_fixtures
):
    # Emits a plausible row AND writes >128KB to stderr (verifying no pipe deadlock) before exiting 1.
    spawned = _install_fake_tabix(
        tmp_path,
        monkeypatch,
        """
import sys
sys.stdout.write("chr1\\t0\\t20\\tG0\\tENSG0002\\t1\\t9\\t12\\t0\\t20\\tdesc\\n")
sys.stdout.flush()
sys.stderr.write(("err /secret/server/path/genes.bed.bgz\\n") * 4000)
sys.stderr.flush()
sys.exit(2)
""",
    )
    client = _make_client()
    cell = {"chromosome": "chr1", "order": 14, "i": 10}

    with pytest.raises(common.TabixQueryError) as exc_info:
        common.tabix_query("chr1:10-11", "/secret/server/path/genes.bed.bgz")
    assert exc_info.value.returncode == 2
    assert "/secret/server/path" not in str(exc_info.value)

    for route in ("/genes/fetch_genes", "/csns/paths_by_order"):
        resp = client.post(route, json={"regions": [cell]})
        assert resp.status_code == 503, route
        raw_text = resp.get_data(as_text=True)
        assert "G0" not in raw_text, f"Partial row leaked from {route}"
        assert "/secret/server/path" not in raw_text, f"Raw path leaked from {route}"
    _assert_all_reaped(spawned)


def test_missing_tabix_binary_returns_503(monkeypatch, csn_fixtures):
    monkeypatch.setattr(common, "TABIX_BIN", "/nonexistent/tabix/binary")
    client = _make_client()
    cell = {"chromosome": "chr1", "order": 14, "i": 10}

    for route in ("/genes/fetch_genes", "/csns/paths_by_order"):
        resp = client.post(route, json={"regions": [cell]})
        assert resp.status_code == 503, route
        assert "/nonexistent/tabix/binary" not in resp.get_data(as_text=True)
