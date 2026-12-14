"""
Bootstrap script to initialize the `np_dual_axis_synergy` workspace for Antigravity on PC.
Run:
  python setup_antigravity_workspace.py --target-dir ./np_dual_axis_synergy_local
"""

from __future__ import annotations

import argparse
from pathlib import Path

DIRS = [
    "configs",
    "external/biotransformer",
    "data/raw/compounds",
    "data/raw/curated_db",
    "data/raw/taxonomy",
    "data/raw/ppi",
    "data/raw/pathways",
    "data/raw/omics",
    "data/resolved",
    "data/uploads",
    "data/cache/chembl_cache",
    "data/cache/pubmed_cache",
    "src/np_synergy/common",
    "src/np_synergy/stage1_metabolism",
    "src/np_synergy/stage2_systemic_targets",
    "src/np_synergy/stage3_gut_axis",
    "src/np_synergy/stage4_synergy_graph",
    "src/np_synergy/stage5_ppi_topology",
    "src/np_synergy/stage6_transcriptomics",
    "src/np_synergy/stage7_spatial",
    "runs",
    "reports",
    "jobs",
    "logs",
]

BATCH_YAML = """global:
  random_seed: 42
  biotransformer_jar: "external/biotransformer/biotransformer-3.0.0.jar"
  chembl_cache_dir: "data/cache/chembl_cache"
  herb2_targets_csv: "data/raw/curated_db/herb2_targets.csv"
  tmmc2_targets_csv: "data/raw/curated_db/tmmc2_targets.csv"
  masi_interactions_csv: "data/raw/curated_db/masi_v2_interactions.csv"
  masi_mmi_csv: "data/raw/curated_db/masi_v2_mmi.csv"
  gutmgene_l2_l3_csv: "data/raw/curated_db/gutmgene_v2_microbe_metabolite.csv"
  gutmgene_l3_l4_csv: "data/raw/curated_db/gutmgene_v2_metabolite_gene.csv"
  gutmgene_l2_l4_csv: "data/raw/curated_db/gutmgene_v2_microbe_gene.csv"
  ncbi_names_dmp: "data/raw/taxonomy/names.dmp"
  ncbi_nodes_dmp: "data/raw/taxonomy/nodes.dmp"
  kegg_gmt: "data/raw/pathways/KEGG_2021_Human.gmt"
  string_info_gz: "data/raw/ppi/9606.protein.info.v12.0.txt.gz"
  string_links_gz: "data/raw/ppi/9606.protein.links.v12.0.txt.gz"

params:
  bt_type: "hgut"
  bt_steps: 2
  min_pchembl_exact: 6.0
  similarity_threshold_pct: 70
  ppi_min_score: 700
  ppi_permutations: 2000
  aucell_top_frac: 0.05
  spatial_moran_perms: 500
  spatial_block_bootstraps: 500

herbs: {}
"""

ENV_YML = """name: np_dual_axis_synergy
channels:
  - conda-forge
  - bioconda
dependencies:
  - python=3.10
  - openjdk=17
  - snakemake-minimal>=8.10
  - graphviz
  - rdkit>=2024.03
  - numpy>=1.26,<2.0
  - pandas>=2.1
  - scipy>=1.11
  - networkx>=3.2
  - matplotlib>=3.8
  - pyyaml>=6.0
  - requests>=2.31
  - duckdb>=1.0
  - scanpy>=1.10
  - anndata>=0.10
  - squidpy>=1.5
  - pip
  - pip:
      - gseapy>=1.1
      - py4cytoscape>=1.9
      - pyvis>=0.3
      - streamlit>=1.35
      - plotly>=5.20
"""


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--target-dir", type=Path, default=Path("./np_dual_axis_synergy_workspace"))
    args = parser.parse_args()

    root = args.target_dir.resolve()
    for d in DIRS:
        pkg_dir = root / d
        pkg_dir.mkdir(parents=True, exist_ok=True)
        if pkg_dir.parts[-1].startswith(("stage", "common")) or pkg_dir.name == "np_synergy":
            init_f = pkg_dir / "__init__.py"
            if not init_f.exists():
                init_f.write_text("", encoding="utf-8")

    (root / "configs/batch_samples.yaml").write_text(BATCH_YAML.strip() + "\n", encoding="utf-8")
    (root / "environment.yml").write_text(ENV_YML.strip() + "\n", encoding="utf-8")
    print(f"Workspace initialized at: {root}")


if __name__ == "__main__":
    main()
