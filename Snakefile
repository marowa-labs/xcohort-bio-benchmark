# Reproducible local workflow. Real-cohort rules download public files.
# The demo rule stays offline.

configfile: "configs/demo.yaml"

rule all:
    input:
        "results/demo/metrics.csv",
        "reports/demo_report.md",

rule demo:
    output:
        "results/demo/metrics.csv",
        "results/demo/summary.json",
    shell:
        "xcohort demo --outdir results/demo"

rule fetch:
    output:
        "data/raw/manifest.json",
    shell:
        "xcohort fetch --raw-dir data/raw"

rule synthetic:
    output:
        "results/synthetic/metrics.csv",
    shell:
        "xcohort benchmark --config configs/synthetic.yaml"

rule real:
    input:
        "data/raw/manifest.json",
    output:
        "results/real/metrics.csv",
        "results/real/summary.json",
    shell:
        "xcohort benchmark --config configs/real.yaml"

rule report:
    input:
        "results/demo/metrics.csv",
    output:
        "reports/demo_report.md",
    shell:
        "xcohort report --results results/demo --output reports/demo_report.md"
