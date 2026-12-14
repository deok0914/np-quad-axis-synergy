configfile: "configs/batch_samples.yaml"

FORMULAS = list(config.get("herbs", {}).keys()) or [
    "Scutellaria_Coptis_Colitis",
    "Ginseng_Atractylodes_GutImmune",
    "Rhubarb_Licorice_Barrier",
]

rule all:
    input:
        expand("reports/{sample}/synergy_report.html", sample=FORMULAS),
        expand("reports/{sample}/manuscript_draft.md", sample=FORMULAS),
        expand("reports/{sample}/pmid_integrity_audit.json", sample=FORMULAS),

rule run_synergy_report:
    output:
        html="reports/{sample}/synergy_report.html",
        metrics="reports/{sample}/synergy_comparison_metrics.json",
    shell:
        "python generate_synergy_report.py --formula {wildcards.sample}"

rule run_pubmed_rag:
    input:
        metrics="reports/{sample}/synergy_comparison_metrics.json",
    output:
        md="reports/{sample}/manuscript_draft.md",
        audit="reports/{sample}/pmid_integrity_audit.json",
    shell:
        "python pubmed_rag_manuscript_agent.py --slug {wildcards.sample} --no-llm"
