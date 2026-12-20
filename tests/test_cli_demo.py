from pathlib import Path

from xcohort.cli import main


def test_demo_cli_writes_metrics_and_figures(tmp_path: Path):
    outdir = tmp_path / "demo"
    code = main(["demo", "--outdir", str(outdir)])
    assert code == 0
    assert (outdir / "metrics.csv").exists()
    assert (outdir / "summary.json").exists()
    assert (outdir / "figures" / "naive_vs_loco_auroc.png").exists()
    assert (outdir / "technical_report.md").exists()
    text = (outdir / "technical_report.md").read_text()
    assert "fixture" in text
    assert "not estimates of performance on patient cohorts" in text
