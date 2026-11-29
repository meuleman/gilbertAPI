"""compare.py: setup parsing, blind labelling and report writing, with the model call faked."""
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import compare  # noqa: E402


def test_parse_setup():
    s = compare.parse_setup("a:prompt=p.txt,model=m,effort=low")
    assert s == {"name": "a", "prompt": "p.txt", "env": {"LLM_MODEL": "m", "LLM_EFFORT": "low"}}


def test_blind_report_and_key(tmp_path, monkeypatch):
    for n in ("p1", "p2"):
        (tmp_path / f"{n}.txt").write_text(n + " {{ query }}")
    cases = tmp_path / "cases.jsonl"
    cases.write_text("".join(json.dumps({"id": f"c{i}", "type": "single_region", "query": f"q{i}"}) + "\n" for i in range(3)))
    monkeypatch.setattr(compare.llm, "generate", lambda prompt: "out:" + prompt)
    monkeypatch.setattr(compare.llm, "describe_backend", lambda: "fake")
    monkeypatch.setattr(compare, "HERE", str(tmp_path))
    compare.main(["--cases", str(cases), "--blind",
                  "--setup", f"one:prompt={tmp_path}/p1.txt", "--setup", f"two:prompt={tmp_path}/p2.txt"])
    out = tmp_path / "eval" / "out"
    report = next(out.glob("*.md")).read_text()
    key = json.loads(next(out.glob("*.key.json")).read_text())
    assert "one" not in report.split("Blind mode")[1] and set(key) == {"c0", "c1", "c2"}
    assert all(sorted(v.values()) == ["one", "two"] for v in key.values())
    assert "out:p1 q0" in report and "out:p2 q0" in report
