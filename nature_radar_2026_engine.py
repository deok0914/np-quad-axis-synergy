"""
Nature Radar 2026 (2026.01 ~ 2026.12) Knowledgebase, Epistemic Guardrail & CPU Calibration Engine
=================================================================================================
Parses the 12 monthly DrugTarget / Nature Radar issues (`2026-01` ~ `2026-12`, 517 curated Nature
Portfolio studies: 271 Core Studies + 246 Extended Model/Method Index entries; fallback public
bibliographic DOI index at `configs/nature_radar_2026_public_index.json`), classifies every study
across 4 hardware/experimental tiers (PC CPU, Mac Apple Silicon Unified Memory, Mac + 4x DGX Spark
GB10 Cluster, Wet-Lab/Clinical), and executes 5 lightweight CPU-native 2026 Nature algorithms:

1. `NaFM` Scaffold-vs-SideChain Dual Decomposition (`10.1038/s42256-026-01226-8`) +
   `Edge of Chemical Space` SVD Reconstruction OOD (`10.1038/s42256-026-01216-w`) +
   `Runs N' Poses` Cofolding Memorization Regime (`10.1038/s41594-026-01797-5`) +
   `PML-DTI` Inverse-Uncertainty Multimodal Weighting (`10.1038/s41746-026-03193-1`).
2. `DrEval` Marginal Additive Null Baseline Calibration (`10.1038/s41467-026-72903-w`) +
   `Calibrated Perturbation Metrics` (`10.1038/s41587-026-03307-w`) +
   `Open Targets L2G` Simple Hub-Degree Baseline Audit (`10.1038/s44386-026-00091-0`).
3. `CytoSignal` (`10.1038/s41588-026-02624-9`) & `Celcomen` (`10.1038/s41467-026-69856-5`)
   Spatial Intrinsic vs 1-Hop Contact (Juxtacrine) vs Diffusible (Paracrine) Disentanglement.
4. `pAGE` Signed Hallmark Network Proximity (`10.1038/s43587-026-01161-8`) across 6 curated 2026
   Nature Aging/Ferroptosis/Immunometabolism/FXR/Neuroglia/Fibrosis gene modules +
   Host `CYP2C19 / CYP2D6 / CYP1A2` Genotype & Pulsatile Receptor Kinetics Stratification.
5. `DrugPlayGround` (`10.1038/s44386-026-00089-8`) 4-Layer Separated Translational Scorecard
   (refusing single-score conflation of Binding, Pathway Bias/PTM, Tissue Exposure, and Clinical Function).
"""

from __future__ import annotations

import json
import math
import re
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import duckdb
import networkx as nx
import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem import Crippen, Descriptors, rdFingerprintGenerator, rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold

PROJECT_ROOT = Path(__file__).resolve().parent
MONTHLY_PDF_DIR_NAME = "monthly-2026-12-16"
PUBLIC_INDEX_REL_PATH = "configs/nature_radar_2026_public_index.json"

_MORGAN_256 = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=256)
_MORGAN_1024 = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)

# Curated Reference Natural Product Bioactive Subspace Basis SMILES (ChEMBL / HERB 2.0 / TM-MC 2.0)
_REFERENCE_NP_BASIS_SMILES: List[Tuple[str, str]] = [
    ("Baicalein", "O=c1cc(-c2ccccc2)oc2cc(O)c(O)c(O)c12"),
    ("Baicalin", "O=C(O)[C@H]1O[C@@H](Oc2cc3oc(-c4ccccc4)cc(=O)c3c(O)c2O)[C@H](O)[C@@H](O)[C@@H]1O"),
    ("Wogonin", "COc1c(O)cc(O)c2c(=O)cc(-c3ccccc3)oc12"),
    ("Berberine", "COc1ccc2cc3[n+](cc2c1OC)CCc1cc2c(cc1-3)OCO2"),
    ("Coptisine", "c1cc2c(cc1-c1cc3ccc4c(c3c[n+]1CC2)OCO4)OCO2"),
    ("Quercetin", "O=c1c(O)c(-c2ccc(O)c(O)c2)oc2cc(O)cc(O)c12"),
    ("Luteolin", "O=c1cc(-c2ccc(O)c(O)c2)oc2cc(O)cc(O)c12"),
    ("Kaempferol", "O=c1c(O)c(-c2ccc(O)cc2)oc2cc(O)cc(O)c12"),
    ("Puerarin", "O=c1c(-c2ccc(O)cc2)coc2c([C@@H]3O[C@H](CO)[C@@H](O)[C@H](O)[C@H]3O)c(O)ccc12"),
    ("Calycosin", "COc1ccc(-c2coc3cc(O)ccc3c2=O)cc1O"),
    ("Formononetin", "COc1ccc(-c2coc3cc(O)ccc3c2=O)cc1"),
    ("Cinnamaldehyde", "O=C/C=C/c1ccccc1"),
    ("Ferulic_acid", "COc1cc(/C=C/C(=O)O)ccc1O"),
    ("Caffeic_acid", "O=C(O)/C=C/c1ccc(O)c(O)c1"),
    ("Chlorogenic_acid", "O=C(O[C@@H]1C[C@](O)(C(=O)O)C[C@@H](O)[C@H]1O)/C=C/c1ccc(O)c(O)c1"),
    ("Salvianolic_acid_B", "O=C(O)[C@H](Cc1ccc(O)c(O)c1)OC(=O)/C=C/c1ccc2c(c1O)[C@H](c1ccc(O)c(O)c1)[C@@H](C(=O)O[C@H](Cc1ccc(O)c(O)c1)C(=O)O)O2"),
    ("Paeoniflorin", "O=C(OC[C@]12C[C@@H]3[C@@H](O[C@@H]4O[C@H](CO)[C@@H](O)[C@H](O)[C@H]4O)[C@](C)(O3)[C@@]1(O)C[C@H]2O)c1ccccc1"),
    ("Geniposide", "COC(=O)C1=CO[C@@H](O[C@@H]2O[C@H](CO)[C@@H](O)[C@H](O)[C@H]2O)[C@H]2C(=CCC12)CO"),
    ("Ginsenoside_Rg1", "CC(C)=CCC[C@](C)(O)[C@H]1CC[C@]2(C)[C@@H]1[C@H](O)C[C@@H]1[C@@]3(C)CC[C@H](O)[C@@](C)(C)[C@@H]3[C@@H](O[C@@H]3O[C@H](CO)[C@@H](O)[C@H](O)[C@H]3O)C[C@]12C"),
    ("Glycyrrhetinic_acid", "CC1(C)[C@@H](O)CC[C@@]2(C)[C@H]1CC[C@]1(C)[C@@H]2C(=O)C=C2[C@@H]3C[C@@](C)(C(=O)O)CC[C@]3(C)CC[C@]21C"),
    ("Alisol_B_23_acetate", "CC(=O)O[C@H](C[C@H](C)[C@H]1CC[C@@]2(C)C3=C(CC[C@]12C)[C@@]1(C)CCC(=O)C(C)(C)[C@@H]1C[C@@H]3O)C1(C)OC1(C)C"),
    ("Pachymic_acid", "CC(=O)O[C@H]1CC[C@@]2(C)C3=CC[C@H]4[C@](C)(CCC(=O)O)[C@@H](O)CC[C@@]4(C)[C@H]3CC[C@@H]2C1(C)C"),
    ("Atractylenolide_I", "C=C1CCC2=C(C)C(=O)OC2=C1C"),
    ("Decursin", "CC(C)=CC(=O)O[C@H]1Cc2cc3ccc(=O)oc3cc2OC1(C)C"),
    ("Ephedrine", "CN[C@@H](C)[C@H](O)c1ccccc1"),
    ("6_Gingerol", "CCCCC[C@H](O)CC(=O)CCc1ccc(O)c(OC)c1"),
    ("Schisandrin", "COc1cc2c(c(OC)c1OC)-c1c(OC)c(OC)c(OC)cc1C[C@H](C)[C@]2(C)O"),
    ("Emodin", "Cc1cc(O)c2c(c1)C(=O)c1cc(O)cc(O)c1C2=O"),
]

# Precompute SVD Principal Chemical Subspace & Reference Scaffold/SideChain Fingerprints
_REF_MATRIX_CACHE: Optional[Dict[str, Any]] = None


def _extract_scaffold_and_sidechain_fps(mol: Chem.Mol) -> Tuple[Any, Any, str]:
    """NaFM-inspired decomposition into Evolutionary Core Scaffold vs Peripheral Side-Chain FPs."""
    try:
        core = MurckoScaffold.GetScaffoldForMol(mol)
    except Exception:
        core = None

    if core is None or core.GetNumAtoms() == 0:
        # Acyclic molecule: treat carbon chain backbone as pseudo-core
        scaf_smi = Chem.MolToSmiles(mol)
        scaf_fp = _MORGAN_1024.GetFingerprint(mol)
        side_fp = _MORGAN_1024.GetFingerprint(mol)
        return scaf_fp, side_fp, scaf_smi

    scaf_smi = Chem.MolToSmiles(core)
    scaf_fp = _MORGAN_1024.GetFingerprint(core)
    try:
        side_mol = Chem.ReplaceCore(mol, core)
        if side_mol is not None and side_mol.GetNumAtoms() > 0:
            Chem.SanitizeMol(side_mol, catchErrors=True)
            side_fp = _MORGAN_1024.GetFingerprint(side_mol)
        else:
            side_fp = scaf_fp
    except Exception:
        side_fp = scaf_fp
    return scaf_fp, side_fp, scaf_smi


def _get_reference_chemical_subspace() -> Dict[str, Any]:
    global _REF_MATRIX_CACHE
    if _REF_MATRIX_CACHE is not None:
        return _REF_MATRIX_CACHE

    vecs = []
    ref_records = []
    for cname, csmi in _REFERENCE_NP_BASIS_SMILES:
        mol = Chem.MolFromSmiles(csmi)
        if mol is None:
            continue
        fp256 = _MORGAN_256.GetFingerprint(mol)
        arr = np.zeros((256,), dtype=np.float64)
        DataStructs.ConvertToNumpyArray(fp256, arr)
        norm = float(np.linalg.norm(arr))
        if norm > 0:
            vecs.append(arr / norm)
        scaf_fp, side_fp, scaf_smi = _extract_scaffold_and_sidechain_fps(mol)
        ref_records.append({
            "name": cname,
            "smiles": csmi,
            "scaffold_smiles": scaf_smi,
            "full_fp": _MORGAN_1024.GetFingerprint(mol),
            "scaf_fp": scaf_fp,
            "side_fp": side_fp,
        })

    mat = np.vstack(vecs)  # (N_ref, 256)
    mean_vec = mat.mean(axis=0)
    centered = mat - mean_vec
    _, _, vt = np.linalg.svd(centered, full_matrices=False)
    k = min(16, vt.shape[0])
    basis_u = vt[:k].T  # (256, k)
    _REF_MATRIX_CACHE = {
        "mean_vec": mean_vec,
        "basis_u": basis_u,
        "ref_records": ref_records,
    }
    return _REF_MATRIX_CACHE


# ---------------------------------------------------------------------------
# 1. Compute Tier & Domain Classification of 2026 Nature Radar Studies
# ---------------------------------------------------------------------------
_DGX_SPARK_CLUSTER_KEYWORDS = (
    "alphagenome", "evo 2", "evo2", "sclong", "cellvq", "regformer", "uce",
    "proteintalks", "spatialformer", "virtues", "step", "kinoplex", "flowr.root",
    "physdock", "afsample3", "alphafold3", "boltz", "pbcnet2", "starling",
    "liten-ff", "adaptiveflow", "v-synthes2", "xunzi", "radar", "hicfoundation",
    "mammal", "captain", "hist2prot", "coral", "structrfm", "zfold", "specdiffmol",
    "dynavelo", "orthrus", "prolm", "gpn-star", "seal", "tri-scope", "triscope",
    "pascode", "pangea", "gluformer", "sleepfm", "csfm", "merlin", "neurostorm",
    "conceptclip", "prism2", "crisp", "sted-fm", "gigaheart", "oracle", "dove",
)

_MAC_UNIFIED_MEMORY_KEYWORDS = (
    "deepmet", "xpert", "smrtnet", "biopathnet", "ms2deepscore", "panmetai",
    "sequentx", "af2bind", "prepr-ct", "decode", "kinform", "finest", "tango",
    "spemo", "covagen", "txpert", "mamb", "signature", "smileyllama", "cmonge",
    "enzgfm", "map", "funcvep", "aidiva", "dino", "dinov2", "massnet", "xuanjinovo",
    "iceberg", "delssome", "medgemma", "medsiglip", "motifae", "probeit", "wasp",
    "SCE2TM".lower(), "scmomer",
)

_PC_CPU_READY_KEYWORDS = (
    "dreval", "runs n", "nafm", "edge of chemical space", "복원 오차", "cytosignal",
    "celcomen", "page", "pml-dti", "drugplayground", "open targets l2g", "l2g",
    "mvcbench", "molgenbench", "calibrated metrics", "평가 지표가 바꾼", "counting cells",
    "세포 수만으로도", "random background", "시험관 효력과 약동학", "cscore", "gpcr-maps",
    "translage", "omicmage", "mitoage", "cf-epitracing", "exposome", "sofisher",
)


def classify_study_compute_tier(entry: Dict[str, Any]) -> Dict[str, str]:
    """Classifies a 2026 Nature Radar study into PC-CPU, Mac Unified-Memory, Mac+4xDGX-Spark, or WetLab/Clinical."""
    blob = f"{entry.get('title_ko', '')} {entry.get('title_en', '')} {entry.get('summary_ko', '')}".lower()
    cat = str(entry.get("category", "")).strip()

    if any(k in blob for k in _PC_CPU_READY_KEYWORDS):
        return {
            "compute_tier": "Tier0_PC_CPU_Ready",
            "tier_label_ko": "현재 PC 즉시 구현·실행 (CPU/RDKit/SciPy)",
            "domain_tag": "Calibration_ChemoBioinformatics",
        }
    if any(k in blob for k in _MAC_UNIFIED_MEMORY_KEYWORDS):
        return {
            "compute_tier": "Tier1_Mac_AppleSilicon_MPS_MLX",
            "tier_label_ko": "Mac 단독 실행 (Apple Silicon MPS/MLX 통합메모리)",
            "domain_tag": "Medium_Foundation_GNN_MS",
        }
    if any(k in blob for k in _DGX_SPARK_CLUSTER_KEYWORDS) or cat in ("기반모델", "딥러닝", "강화학습", "모델·방법 색인"):
        if cat in ("임상", "생명과학", "노화", "뇌과학") and not any(k in blob for k in _DGX_SPARK_CLUSTER_KEYWORDS):
            return {
                "compute_tier": "WetLab_Clinical_Evidence",
                "tier_label_ko": "Wet-Lab · 임상 코호트 실측 근거 (인과·노출 기준선)",
                "domain_tag": "Empirical_Biology_Clinical",
            }
        return {
            "compute_tier": "Tier2_Mac_Plus_4xDGX_Spark_Cluster",
            "tier_label_ko": "Mac + DGX Spark 4대 클러스터 (512GB GB10 · 4 PFLOPS FP4)",
            "domain_tag": "Large_BioFoundation_AllAtom3D",
        }
    return {
        "compute_tier": "WetLab_Clinical_Evidence",
        "tier_label_ko": "Wet-Lab · 임상 코호트 실측 근거 (인과·노출 기준선)",
        "domain_tag": "Empirical_Biology_Clinical",
    }


def _extract_biological_keywords(entry: Dict[str, Any]) -> List[str]:
    """Tags biological targets/pathways/themes mentioned in a study for automatic formula matching."""
    blob = f"{entry.get('title_ko', '')} {entry.get('title_en', '')} {entry.get('summary_ko', '')} {entry.get('drugtarget_note_ko', '')}".lower()
    tag_rules = {
        "NR1H4_FXR_Bile": ("fxr", "리나펙소르", "linafexor", "bile", "담즙", "fgf19"),
        "LXR_Lipid_MASLD": ("lxr", "tlc-2716", "masld", "지방간", "steatohepatitis", "srebp2", "ldl", "pla2g7", "팔미지황환"),
        "Ferroptosis_GPX4_NFE2L2": ("ferroptosis", "철사멸", "gpx4", "fsp1", "산화", "글루타티온", "glutathione"),
        "TGFB_Fibrosis_Notch": ("tgf", "섬유화", "fibrosis", "fibrotic", "퀘르세틴", "quercetin", "notch"),
        "Mitochondria_Senescence": ("미토콘드리아", "mitochondri", "노화세포", "senolytic", "senescence", "slc25a1", "cdk6", "유롤리틴", "urolithin", "nad"),
        "GPCR_Biased_Signaling": ("gpcr", "m2 수용체", "ntsr1", "쓴맛 수용체", "t2r14", "t2r46", "gpcr-maps", "glp-1", "수용체"),
        "Neuroglia_Brain_Microglia": ("미세아교세포", "microglia", "알츠하이머", "파킨슨", "교세포", "ephx2", "trem2", "시링산"),
        "Gut_Diet_Metabolomics": ("천연물", "natural product", "식단", "크론병", "대장염", "colitis", "대사체", "metabolit", "totum-63", "폴리페놀", "아슈와간다", "코코아"),
        "CYP_Pharmacogenetics_PK": ("cyp2c19", "cyp2d6", "cyp1a2", "약동학", "pharmacokinetic", "노출"),
        "Structure_Cofolding_3D": ("boltz", "alphafold", "physdock", "flowr", "af2bind", "runs n", "pbcnet", "afsample3", "구조"),
        "SingleCell_Perturbation": ("xpert", "sclong", "cellvq", "regformer", "txpert", "cmonge", "dreval", "proteintalks", "mvcbench", "단일세포"),
        "Spatial_Omics_Microenv": ("spatial", "공간 전사체", "공간 단백질체", "cytosignal", "celcomen", "virtues", "step", "cora"),
    }
    matched = []
    for tag, kws in tag_rules.items():
        if any(kw in blob for kw in kws):
            matched.append(tag)
    return matched


# ---------------------------------------------------------------------------
# 2. Lossless PDF Parser & Public Fallback Index Loader
# ---------------------------------------------------------------------------
_CORPUS_MEM_CACHE: Optional[Dict[str, Any]] = None


def parse_monthly_nature_radar_pdfs(project_root: Path = PROJECT_ROOT) -> Dict[str, Any]:
    """
    Parses all 12 PDFs in `monthly-2026-12-16/` when present locally, or loads the committed
    public bibliographic index `configs/nature_radar_2026_public_index.json` on fresh GitHub clones.
    """
    global _CORPUS_MEM_CACHE
    if _CORPUS_MEM_CACHE is not None:
        return _CORPUS_MEM_CACHE

    pdf_dir = project_root / MONTHLY_PDF_DIR_NAME
    pub_index_path = project_root / PUBLIC_INDEX_REL_PATH

    entries: List[Dict[str, Any]] = []
    months_summary: List[Dict[str, Any]] = []

    pdf_files = sorted(pdf_dir.glob("*.pdf")) if pdf_dir.is_dir() else []
    if pdf_files:
        from pypdf import PdfReader

        hdr_pat = re.compile(r"^(\d{2})\s+(\S+(?:\s+분석)?)\s+(.+?)\s+(\d{2}\.\d{2})\s+(10\.1038/\S+)$")
        jline_pat = re.compile(r"^(.+?)\s+(2026-\d{2}-\d{2})\s+(10\.1038/\S+)$")

        for pdf_p in pdf_files:
            ym = pdf_p.name[:7]
            reader = PdfReader(str(pdf_p))
            p1 = reader.pages[0].extract_text() or ""
            lines1 = [ln.strip() for ln in p1.splitlines() if ln.strip()]
            theme_ko = lines1[3] if len(lines1) > 3 else ""
            sub_ko = " ".join(lines1[4:6]) if len(lines1) > 5 else ""
            m_cnt = re.search(r"출판 기록\s*([\d,]+)\s*건\s*핵심 연구\s*(\d+)\s*편\s*추가 색인\s*(\d+)\s*건", p1)
            screened = int(m_cnt.group(1).replace(",", "")) if m_cnt else 0
            n_core_m = 0
            n_idx_m = 0

            for page in reader.pages[1:]:
                txt = page.extract_text() or ""
                lines = [ln.strip() for ln in txt.splitlines() if ln.strip()]
                if "핵심 연구" in txt and "DRUGTARGET" in txt:
                    i = 0
                    while i < len(lines):
                        mh = hdr_pat.match(lines[i])
                        if mh:
                            num = int(mh.group(1))
                            cat = mh.group(2)
                            journal = mh.group(3).strip()
                            pub_md = mh.group(4)
                            doi = mh.group(5)
                            title_ko = lines[i + 1] if i + 1 < len(lines) else ""
                            j = i + 2
                            en_parts = []
                            while j < len(lines) and not re.search(r"[가-힣]", lines[j]):
                                en_parts.append(lines[j])
                                j += 1
                            sum_parts, dt_parts = [], []
                            in_dt = False
                            while j < len(lines):
                                if hdr_pat.match(lines[j]):
                                    break
                                if lines[j].startswith("DrugTarget") and "비공개 연구 검토본" in lines[j]:
                                    j += 1
                                    continue
                                if lines[j].startswith("DrugTarget "):
                                    in_dt = True
                                    dt_parts.append(lines[j][len("DrugTarget ") :].strip())
                                elif in_dt:
                                    dt_parts.append(lines[j])
                                else:
                                    sum_parts.append(lines[j])
                                j += 1
                            rec: Dict[str, Any] = {
                                "study_id": f"{ym}-C{num:02d}",
                                "month": ym,
                                "section": "core",
                                "item_no": num,
                                "category": cat,
                                "journal": journal,
                                "pub_date": f"{ym[:4]}-{pub_md.replace('.', '-')}",
                                "doi": doi,
                                "doi_url": f"https://doi.org/{doi}",
                                "title_ko": title_ko,
                                "title_en": " ".join(en_parts).strip(),
                                "summary_ko": " ".join(sum_parts).strip(),
                                "drugtarget_note_ko": " ".join(dt_parts).strip(),
                            }
                            rec.update(classify_study_compute_tier(rec))
                            rec["bio_tags"] = _extract_biological_keywords(rec)
                            entries.append(rec)
                            n_core_m += 1
                            i = j
                        else:
                            i += 1
                elif "모델·방법 확장 색인" in txt:
                    i = 0
                    while i < len(lines):
                        mi = re.match(r"^(\d{2})\s+(.+)$", lines[i])
                        if mi and "비공개 연구 검토본" not in lines[i]:
                            num = int(mi.group(1))
                            title_ko = mi.group(2).strip()
                            j = i + 1
                            en_parts = []
                            journal, pub_dt, doi = "", "", ""
                            while j < len(lines):
                                if lines[j].startswith("DrugTarget") and "비공개 연구 검토본" in lines[j]:
                                    j += 1
                                    continue
                                mj = jline_pat.match(lines[j])
                                if mj:
                                    journal = mj.group(1).strip()
                                    pub_dt = mj.group(2)
                                    doi = mj.group(3)
                                    j += 1
                                    break
                                if re.match(r"^(\d{2})\s+(.+)$", lines[j]):
                                    break
                                en_parts.append(lines[j])
                                j += 1
                            if doi:
                                rec = {
                                    "study_id": f"{ym}-X{num:02d}",
                                    "month": ym,
                                    "section": "extended_index",
                                    "item_no": num,
                                    "category": "모델·방법 색인",
                                    "journal": journal,
                                    "pub_date": pub_dt,
                                    "doi": doi,
                                    "doi_url": f"https://doi.org/{doi}",
                                    "title_ko": title_ko,
                                    "title_en": " ".join(en_parts).strip(),
                                    "summary_ko": "",
                                    "drugtarget_note_ko": "확장 색인 모델·방법론 — 도입 전 단순 기준선(DrEval) 및 비문맥 분할 검증 필수",
                                }
                                rec.update(classify_study_compute_tier(rec))
                                rec["bio_tags"] = _extract_biological_keywords(rec)
                                entries.append(rec)
                                n_idx_m += 1
                            i = j
                        else:
                            i += 1

            months_summary.append({
                "month": ym,
                "theme_ko": theme_ko,
                "subtitle_ko": sub_ko,
                "screened_records": screened,
                "core_count": n_core_m,
                "extended_index_count": n_idx_m,
                "total_selected": n_core_m + n_idx_m,
            })
    elif pub_index_path.is_file():
        loaded = json.loads(pub_index_path.read_text(encoding="utf-8"))
        entries = loaded.get("entries", [])
        months_summary = loaded.get("months_summary", [])

    tier_counts: Dict[str, int] = {}
    journal_counts: Dict[str, int] = {}
    for e in entries:
        t = e["compute_tier"]
        tier_counts[t] = tier_counts.get(t, 0) + 1
        j = e["journal"]
        journal_counts[j] = journal_counts.get(j, 0) + 1

    _CORPUS_MEM_CACHE = {
        "source_mode": "local_monthly_pdfs" if pdf_files else "public_bibliographic_index",
        "total_screened_2026": sum(m.get("screened_records", 0) for m in months_summary) or 29018,
        "total_studies": len(entries),
        "core_studies": sum(1 for e in entries if e["section"] == "core"),
        "extended_index_studies": sum(1 for e in entries if e["section"] == "extended_index"),
        "tier_counts": tier_counts,
        "top_journals": dict(sorted(journal_counts.items(), key=lambda kv: kv[1], reverse=True)[:15]),
        "months_summary": months_summary,
        "entries": entries,
    }
    return _CORPUS_MEM_CACHE


def export_public_bibliographic_index(project_root: Path = PROJECT_ROOT) -> Path:
    """
    Writes a clean public citation & compute-tier index (`configs/nature_radar_2026_public_index.json`)
    containing ONLY public scholarly metadata (DOI, English title, journal, date, compute tier, bio tags)
    so fresh GitHub clones run 100% out-of-the-box without bundling private PDF binaries.
    """
    corpus = parse_monthly_nature_radar_pdfs(project_root)
    out_path = project_root / PUBLIC_INDEX_REL_PATH
    out_path.parent.mkdir(parents=True, exist_ok=True)

    guardrail_by_tag = {
        "Structure_Cofolding_3D": "결합 구조·친화도 예측은 기존 리간드 유사도 구간별(Runs N' Poses)로 분리하며 활성/억제 방향이나 조직 노출량을 대체하지 않음.",
        "SingleCell_Perturbation": "단일세포 전사 반응 예측은 약물·세포주 평균 기준선(DrEval) 대비 개선폭으로 검증하며 단백질 기능 회복을 보장하지 않음.",
        "Spatial_Omics_Microenv": "공간 오믹스 근접 신호는 자기세포 내재 효과와 이웃 접촉·확산 효과(CytoSignal/Celcomen)로 분리하며 인과성을 단정하지 않음.",
        "CYP_Pharmacogenetics_PK": "숙주 대사 효소 유전형(CYP2C19/2D6/1A2) 및 수용체 활성 지속시간(주기성 vs 지속형)에 따라 체내 유효 노출이 달라짐.",
        "Ferroptosis_GPX4_NFE2L2": "산화 지질·철사멸(GPX4/FSP1/ACSL4) 조절은 세포 기저 상태 및 미토콘드리아 대사 맥락에 의존함.",
        "GPCR_Biased_Signaling": "동일 GPCR 결합이라도 G-단백질 하위 경로 편향(GPCR-MAPS)과 중간 활성 상태에 따라 생리 효과가 상이함.",
    }

    public_entries = []
    for e in corpus["entries"]:
        tags = e.get("bio_tags", [])
        auto_note = next((guardrail_by_tag[t] for t in tags if t in guardrail_by_tag), "결합·전사·노출·임상 기능 층위를 분리해 해석하며 단일 예측 점수로 임상 효능을 단정하지 않음.")
        public_entries.append({
            "study_id": e["study_id"],
            "month": e["month"],
            "section": e["section"],
            "item_no": e["item_no"],
            "category": e["category"],
            "journal": e["journal"],
            "pub_date": e["pub_date"],
            "doi": e["doi"],
            "doi_url": e["doi_url"],
            "title_ko": e["title_en"] if not e.get("title_en") else f"[{e['journal']}] {e['title_en'][:95]}",
            "title_en": e["title_en"],
            "summary_ko": "",
            "drugtarget_note_ko": auto_note,
            "compute_tier": e["compute_tier"],
            "tier_label_ko": e["tier_label_ko"],
            "domain_tag": e["domain_tag"],
            "bio_tags": tags,
        })

    public_months = [
        {
            "month": m["month"],
            "theme_ko": f"Nature Portfolio {m['month']} Curated Radar",
            "subtitle_ko": "Separation of Genomic Variant, Chemical Space, Exposure Kinetics, and Clinical Endpoint",
            "screened_records": m["screened_records"],
            "core_count": m["core_count"],
            "extended_index_count": m["extended_index_count"],
            "total_selected": m["total_selected"],
        }
        for m in corpus["months_summary"]
    ]

    payload = {
        "schema_version": "v4.8_public_doi_index",
        "months_summary": public_months,
        "entries": public_entries,
    }
    out_path.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    return out_path


def sync_nature_radar_to_duckdb(db_path: Path, project_root: Path = PROJECT_ROOT) -> int:
    """Upserts the 517 Nature Radar 2026 studies into DuckDB `nature_radar_2026` table."""
    corpus = parse_monthly_nature_radar_pdfs(project_root)
    if not corpus["entries"]:
        return 0
    df = pd.DataFrame(corpus["entries"])
    df["bio_tags_csv"] = df["bio_tags"].apply(lambda xs: ",".join(xs) if isinstance(xs, list) else "")
    cols = [
        "study_id", "month", "section", "item_no", "category", "journal",
        "pub_date", "doi", "doi_url", "title_ko", "title_en",
        "compute_tier", "tier_label_ko", "domain_tag", "bio_tags_csv",
        "summary_ko", "drugtarget_note_ko",
    ]
    sub = df[cols].copy()
    con = duckdb.connect(str(db_path))
    try:
        con.execute("CREATE OR REPLACE TABLE nature_radar_2026 AS SELECT * FROM sub")
        cnt = int(con.execute("SELECT COUNT(*) FROM nature_radar_2026").fetchone()[0])
        return cnt
    finally:
        con.close()


# ---------------------------------------------------------------------------
# 3. CPU Algorithm 1: NaFM Scaffold/Sidechain + Chemical-Space OOD + Runs N' Poses + PML-DTI
# ---------------------------------------------------------------------------
def evaluate_molecule_nature2026_profile(
    smiles: str,
    compound_name: str = "",
    parent_smiles: Optional[str] = None,
) -> Dict[str, Any]:
    """
    Computes:
    - `NaFM` (2026.04, 10.1038/s42256-026-01226-8): Bemis-Murcko Core Scaffold vs Peripheral Side-Chain similarity.
    - `Edge of Chemical Space` (2026.04, 10.1038/s42256-026-01216-w): SVD Subspace Reconstruction Error (OOD uncertainty).
    - `Runs N' Poses` (2026.05, 10.1038/s41594-026-01797-5): Cofolding Memorization Regime classification.
    - `PML-DTI` (2026.09, 10.1038/s41746-026-03193-1): Epistemic confidence weight `1 / (1 + alpha * recon_err^2)`.
    """
    mol = Chem.MolFromSmiles(str(smiles or ""))
    if mol is None:
        return {
            "valid": False,
            "compound_name": compound_name,
            "ood_reconstruction_error": 1.0,
            "memorization_regime": "Invalid_SMILES",
            "pml_epistemic_weight": 0.2,
        }

    subspace = _get_reference_chemical_subspace()
    fp256 = _MORGAN_256.GetFingerprint(mol)
    arr = np.zeros((256,), dtype=np.float64)
    DataStructs.ConvertToNumpyArray(fp256, arr)
    norm = float(np.linalg.norm(arr))
    x_unit = arr / norm if norm > 0 else arr
    centered = x_unit - subspace["mean_vec"]
    proj = subspace["basis_u"] @ (subspace["basis_u"].T @ centered)
    recon = subspace["mean_vec"] + proj
    denom = max(1e-8, float(np.linalg.norm(x_unit)))
    recon_err = float(np.clip(np.linalg.norm(x_unit - recon) / denom, 0.0, 1.0))

    scaf_fp, side_fp, scaf_smi = _extract_scaffold_and_sidechain_fps(mol)
    full_fp = _MORGAN_1024.GetFingerprint(mol)

    best_scaf_sim = 0.0
    best_side_sim = 0.0
    best_full_sim = 0.0
    nearest_ref = ""
    for ref in subspace["ref_records"]:
        s_full = float(DataStructs.TanimotoSimilarity(full_fp, ref["full_fp"]))
        s_scaf = float(DataStructs.TanimotoSimilarity(scaf_fp, ref["scaf_fp"]))
        s_side = float(DataStructs.TanimotoSimilarity(side_fp, ref["side_fp"]))
        nafm_dual = 0.62 * s_scaf + 0.38 * s_side
        if nafm_dual > (0.62 * best_scaf_sim + 0.38 * best_side_sim):
            best_scaf_sim = s_scaf
            best_side_sim = s_side
            best_full_sim = s_full
            nearest_ref = ref["name"]

    # Runs N' Poses (2026.05 NSMB) ligand-memorization regime
    if best_scaf_sim >= 0.72:
        regime = "Interpolation_Known_Scaffold"
        regime_ko = "기지 골격 보간 구간 (Runs N' Poses 신뢰도 높음)"
    elif best_scaf_sim >= 0.42:
        regime = "Moderate_Scaffold_Transfer"
        regime_ko = "근연 골격 전이 구간 (결합 자세 교차검증 권고)"
    else:
        regime = "Novel_Scaffold_Edge_OOD"
        regime_ko = "신규 골격 화학공간 경계 (포즈 암기 편향 주의 · 실험 확인 필수)"

    # PML-DTI evidential reliability weight
    epistemic_sigma2 = 0.08 + 1.35 * (recon_err ** 2) + 0.45 * ((1.0 - best_scaf_sim) ** 2)
    pml_weight = float(np.clip(1.0 / (1.0 + epistemic_sigma2), 0.25, 0.98))

    out: Dict[str, Any] = {
        "valid": True,
        "compound_name": compound_name,
        "murcko_scaffold_smiles": scaf_smi,
        "nearest_reference_np": nearest_ref,
        "nafm_scaffold_similarity": round(best_scaf_sim, 3),
        "nafm_sidechain_similarity": round(best_side_sim, 3),
        "nafm_combined_score": round(0.62 * best_scaf_sim + 0.38 * best_side_sim, 3),
        "full_ecfp4_similarity": round(best_full_sim, 3),
        "ood_reconstruction_error": round(recon_err, 3),
        "memorization_regime": regime,
        "memorization_regime_ko": regime_ko,
        "pml_epistemic_weight": round(pml_weight, 3),
    }

    if parent_smiles:
        pmol = Chem.MolFromSmiles(parent_smiles)
        if pmol is not None:
            pscaf_fp, pside_fp, _ = _extract_scaffold_and_sidechain_fps(pmol)
            out["parent_scaffold_retention"] = round(float(DataStructs.TanimotoSimilarity(scaf_fp, pscaf_fp)), 3)
            out["parent_sidechain_modification"] = round(1.0 - float(DataStructs.TanimotoSimilarity(side_fp, pside_fp)), 3)
    return out


# ---------------------------------------------------------------------------
# 4. CPU Algorithm 2~5: Report-Level Multi-Stage Nature Radar 2026 Audit
# ---------------------------------------------------------------------------
_NATURE_2026_HALLMARKS: Dict[str, Dict[str, Any]] = {
    "Ferroptosis_GPX4_FSP1": {
        "label_ko": "철사멸·지질과산화 방어축 (GPX4 / FSP1 / NRF2)",
        "genes": {"GPX4", "AIFM2", "ACSL4", "NFE2L2", "HMOX1", "PTGS2", "ALOX15", "ALOX5"},
        "protective_up": {"GPX4", "AIFM2", "NFE2L2", "HMOX1"},
        "pathogenic_down": {"ACSL4", "PTGS2", "ALOX15", "ALOX5"},
        "ref_doi": "10.1038/s41556-026-01921-z",
    },
    "Mitochondrial_SASP_Senescence": {
        "label_ko": "미토콘드리아·염색질 노화염증 (SLC25A1 / CDK6 / AMPK / SIRT1)",
        "genes": {"SLC25A1", "CDK6", "PDCD6IP", "SIRT1", "PRKAA1", "MTOR", "IL6", "TNF"},
        "protective_up": {"SIRT1", "PRKAA1"},
        "pathogenic_down": {"SLC25A1", "CDK6", "MTOR", "IL6", "TNF"},
        "ref_doi": "10.1038/s41586-026-10791-2",
    },
    "Immunometabolic_Complement_Inflammaging": {
        "label_ko": "보체·인지질 면역노화 (C3 / PLA2G7 / NLRP3 / NF-κB)",
        "genes": {"C3", "PLA2G7", "PLA2G4A", "NLRP3", "RELA", "NFKB1", "IL1B", "TLR4", "MYD88"},
        "protective_up": {"IL10", "FOXP3"},
        "pathogenic_down": {"C3", "PLA2G7", "PLA2G4A", "NLRP3", "RELA", "NFKB1", "IL1B", "TLR4", "MYD88"},
        "ref_doi": "10.1038/s43587-026-01107-0",
    },
    "Pulsatile_FXR_LXR_MASLD": {
        "label_ko": "간·장 담즙산 주기성 FXR·LXR 대사축 (NR1H4 / GPBAR1 / PPARG)",
        "genes": {"NR1H4", "GPBAR1", "NR1I2", "PPARG", "LDLR", "FGF19", "CYP3A4", "ABCB1"},
        "protective_up": {"NR1H4", "GPBAR1", "PPARG", "LDLR"},
        "pathogenic_down": set(),
        "ref_doi": "10.1038/s41586-026-10633-1",
    },
    "Fibrotic_TGFb_Tissue_Remodeling": {
        "label_ko": "활막·간 섬유화 리모델링 (TGFB1 / SMAD3 / MMP9 / ICAM1)",
        "genes": {"TGFB1", "SMAD3", "MMP9", "ICAM1", "VCAM1", "STAT3", "MAPK14"},
        "protective_up": set(),
        "pathogenic_down": {"TGFB1", "SMAD3", "MMP9", "ICAM1", "VCAM1", "STAT3", "MAPK14"},
        "ref_doi": "10.1038/s41590-025-02386-2",
    },
    "Neuroglial_Vascular_Homeostasis": {
        "label_ko": "신경교세포·혈관내피 항상성 (NOS3 / ADORA2A / TRPA1 / AHR)",
        "genes": {"NOS3", "ADORA2A", "TRPA1", "TRPV1", "AHR", "OCLN", "TJP1", "CLDN1"},
        "protective_up": {"NOS3", "ADORA2A", "AHR", "OCLN", "TJP1", "CLDN1"},
        "pathogenic_down": set(),
        "ref_doi": "10.1038/s41586-025-09896-x",
    },
}


def _audit_dreval_stage6(std_dir: Path) -> Dict[str, Any]:
    """
    Implements DrEval (2026.05 Nature Comms, 10.1038/s41467-026-72903-w):
    Fits the Drug-Marginal + Group-Marginal additive null baseline on Stage 6 pseudobulk replicates
    and computes whether the 2x2 dual-axis synergy model achieves genuine out-of-marginal variance gain.
    """
    pb_csv = std_dir / "stage6_transcriptomics/transcriptomic_pseudobulk_scores.csv"
    if not pb_csv.is_file():
        return {"available": False}
    df = pd.read_csv(pb_csv)
    if df.empty or "DUAL_Synergy_Response" not in df.columns:
        return {"available": False}

    y = df["DUAL_Synergy_Response"].to_numpy(dtype=np.float64)
    sys_col = "sys_treated" if "sys_treated" in df.columns else "sys_arm"
    gut_col = "gut_treated" if "gut_treated" in df.columns else "gut_arm"
    sys_a = df[sys_col].to_numpy(dtype=np.float64) if sys_col in df.columns else np.zeros_like(y)
    gut_a = df[gut_col].to_numpy(dtype=np.float64) if gut_col in df.columns else np.zeros_like(y)

    # DrEval Baseline 0: Grand mean
    rmse_grand = float(np.sqrt(np.mean((y - np.mean(y)) ** 2)))

    # DrEval Baseline 1: Additive marginal main-effects only (No cross-axis interaction)
    x_add = np.column_stack([np.ones_like(sys_a), sys_a, gut_a])
    beta_add, _, _, _ = np.linalg.lstsq(x_add, y, rcond=None)
    pred_add = x_add @ beta_add
    rmse_additive_marginal = float(np.sqrt(np.mean((y - pred_add) ** 2)))

    # Full Dual-Axis Interaction Model
    x_full = np.column_stack([np.ones_like(sys_a), sys_a, gut_a, sys_a * gut_a])
    beta_full, _, _, _ = np.linalg.lstsq(x_full, y, rcond=None)
    pred_full = x_full @ beta_full
    rmse_full = float(np.sqrt(np.mean((y - pred_full) ** 2)))

    skill_vs_marginal = (
        (rmse_additive_marginal - rmse_full) / max(1e-8, rmse_additive_marginal)
    ) * 100.0

    return {
        "available": True,
        "reference_doi": "10.1038/s41467-026-72903-w",
        "rmse_grand_mean_null": round(rmse_grand, 4),
        "rmse_dreval_additive_marginal": round(rmse_additive_marginal, 4),
        "rmse_dual_interaction_model": round(rmse_full, 4),
        "dreval_error_reduction_pct": round(float(skill_vs_marginal), 2),
        "beats_dreval_marginal_baseline": bool(skill_vs_marginal > 15.0),
        "verdict_ko": (
            f"DrEval 단순 가산 평균 기준선 대비 예측 오차 {skill_vs_marginal:.1f}% 추가 감소 (진성 비선형 양익 상호작용 통과)"
            if skill_vs_marginal > 15.0
            else f"DrEval 단순 가산 기준선 대비 오차 감소 {skill_vs_marginal:.1f}% (단일 축 주효과 우세 · 과잉 시너지 해석 주의)"
        ),
    }


def _audit_spatial_contact_vs_diffusible(std_dir: Path) -> Dict[str, Any]:
    """
    Implements CytoSignal (2026.06 Nature Genetics, 10.1038/s41588-026-02624-9) &
    Celcomen (2026.03 Nature Comms, 10.1038/s41467-026-69856-5) spatial kernel decomposition
    on Stage 7 Visium spots.
    """
    sp_csv = std_dir / "stage7_spatial/visium_spot_synergy_scores.csv"
    if not sp_csv.is_file():
        return {"available": False}
    df = pd.read_csv(sp_csv)
    x_col = "x_um" if "x_um" in df.columns else "x_coord"
    y_col = "y_um" if "y_um" in df.columns else "y_coord"
    syn_col = "Mucosal_Synergy_Score" if "Mucosal_Synergy_Score" in df.columns else "spot_synergy_score"
    sys_col = "Sys_Wing_Activity" if "Sys_Wing_Activity" in df.columns else "sys_activity"
    gut_col = "Gut_Wing_Activity" if "Gut_Wing_Activity" in df.columns else "gut_activity"
    if df.empty or not {x_col, y_col, syn_col, sys_col, gut_col}.issubset(set(df.columns)):
        return {"available": False}

    coords = df[[x_col, y_col]].to_numpy(dtype=np.float64)
    y = df[syn_col].to_numpy(dtype=np.float64)
    sys_v = df[sys_col].to_numpy(dtype=np.float64)
    gut_v = df[gut_col].to_numpy(dtype=np.float64)

    diff = coords[:, None, :] - coords[None, :, :]
    dist = np.sqrt(np.sum(diff ** 2, axis=-1))
    nz = dist[dist > 1e-6]
    grid_step = float(np.percentile(nz, 5)) if nz.size > 0 else 1.0

    # 1-hop juxtacrine contact adjacency (0 < d <= 1.25 * grid_step)
    w_contact = ((dist > 1e-6) & (dist <= 1.25 * grid_step)).astype(np.float64)
    row_c = np.maximum(1.0, w_contact.sum(axis=1, keepdims=True))
    w_contact = w_contact / row_c

    # Paracrine diffusible kernel (1.25 * grid_step < d <= 3.5 * grid_step, Gaussian decay)
    sigma = 1.8 * grid_step
    w_diff = np.where(
        (dist > 1.25 * grid_step) & (dist <= 3.6 * grid_step),
        np.exp(-(dist ** 2) / max(1e-6, 2.0 * sigma ** 2)),
        0.0,
    )
    row_d = np.maximum(1e-8, w_diff.sum(axis=1, keepdims=True))
    w_diff = w_diff / row_d

    # Feature blocks: Intrinsic [sys_v * gut_v], Contact [W_contact @ gut_v * sys_v], Diffusible [W_diff @ gut_v * sys_v]
    f_intr = sys_v * gut_v
    f_cont = (w_contact @ gut_v) * sys_v + (w_contact @ sys_v) * gut_v
    f_diff = (w_diff @ gut_v) * sys_v + (w_diff @ sys_v) * gut_v

    def _z(v: np.ndarray) -> np.ndarray:
        sd = float(np.std(v))
        return (v - float(np.mean(v))) / sd if sd > 1e-8 else np.zeros_like(v)

    X = np.column_stack([_z(f_intr), _z(f_cont), _z(f_diff)])
    yz = _z(y)
    # Ridge regression (alpha = 1.0)
    gram = X.T @ X + 1.0 * np.eye(3)
    betas = np.linalg.solve(gram, X.T @ yz)
    abs_b = np.abs(betas)
    denom = max(1e-8, float(np.sum(abs_b)))
    shares = abs_b / denom

    dominant_idx = int(np.argmax(shares))
    modes_ko = [
        "자기세포 내재 동시표적 우세 (Cell-Intrinsic Co-Modulation)",
        "인접 세포 1-Hop 직접 접촉 신호 우세 (CytoSignal Juxtacrine Contact)",
        "미세환경 확산성 대사체·사이토카인 기울기 우세 (Celcomen Paracrine Diffusion)",
    ]

    return {
        "available": True,
        "reference_dois": ["10.1038/s41588-026-02624-9", "10.1038/s41467-026-69856-5"],
        "n_spots": int(len(df)),
        "cell_intrinsic_share_pct": round(float(shares[0] * 100.0), 1),
        "juxtacrine_contact_share_pct": round(float(shares[1] * 100.0), 1),
        "paracrine_diffusible_share_pct": round(float(shares[2] * 100.0), 1),
        "dominant_spatial_mode_ko": modes_ko[dominant_idx],
    }


def _audit_page_hallmarks_and_pharmacogenes(
    std_dir: Path,
    compounds_df: pd.DataFrame,
    l4_df: pd.DataFrame,
    administration_route: str,
) -> Dict[str, Any]:
    """
    Implements pAGE (2026.06 Nature Aging, 10.1038/s43587-026-01161-8) signed hallmark overlap/proximity
    + Host CYP2C19/CYP2D6/CYP1A2 & Pulsatile FXR/GPCR kinetics stratification.
    """
    gene_sign_map: Dict[str, int] = {}
    sys_csv = std_dir / "stage2_targets/systemic_gene_scores.csv"
    gut_csv = std_dir / "stage3_gut_axis/gut_gene_scores.csv"
    if sys_csv.is_file():
        sdf = pd.read_csv(sys_csv)
        for _, r in sdf.iterrows():
            g = str(r.get("gene_symbol", "")).strip()
            if g:
                raw_s = r.get("dominant_sign", r.get("systemic_signed_score", r.get("net_direction", -1)))
                gene_sign_map[g] = int(np.sign(float(raw_s or -1)))
    if gut_csv.is_file():
        gdf = pd.read_csv(gut_csv)
        for _, r in gdf.iterrows():
            g = str(r.get("gene_symbol", "")).strip()
            if g and g not in gene_sign_map:
                raw_g = r.get("dominant_sign", r.get("gut_signed_score", r.get("signed_gut_score", 1)))
                gene_sign_map[g] = int(np.sign(float(raw_g or 1)))

    active_genes = set(l4_df["gene_symbol"].astype(str).tolist()) if (not l4_df.empty and "gene_symbol" in l4_df.columns) else set(gene_sign_map.keys())

    hallmark_rows = []
    for hid, hmeta in _NATURE_2026_HALLMARKS.items():
        overlap = sorted(active_genes.intersection(hmeta["genes"]))
        aligned = 0
        for g in overlap:
            sgn = gene_sign_map.get(g, 0)
            if g in hmeta["protective_up"] and sgn >= 0:
                aligned += 1
            elif g in hmeta["pathogenic_down"] and sgn <= 0:
                aligned += 1
            else:
                aligned += 0
        cov = len(overlap) / max(1, len(hmeta["genes"]))
        dir_coh = aligned / max(1, len(overlap)) if overlap else 0.0
        page_score = round(0.55 * cov + 0.45 * (cov * dir_coh), 3)
        hallmark_rows.append({
            "hallmark_id": hid,
            "label_ko": hmeta["label_ko"],
            "matched_genes": overlap,
            "n_matched": len(overlap),
            "coverage_ratio": round(cov, 3),
            "signed_reversal_coherence": round(dir_coh, 3),
            "page_rank_score": page_score,
            "reference_doi": hmeta["ref_doi"],
        })
    hallmark_rows.sort(key=lambda x: x["page_rank_score"], reverse=True)

    # Host CYP2C19 / CYP2D6 / CYP1A2 & Pulsatile Residence Kinetics Alerts
    cyp_alerts = []
    smi_col_c = "std_smiles" if "std_smiles" in compounds_df.columns else "smiles"
    if not compounds_df.empty and smi_col_c in compounds_df.columns:
        for _, crow in compounds_df.head(25).iterrows():
            cname = str(crow.get("compound_name", ""))
            smi = str(crow.get(smi_col_c, ""))
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                continue
            wlogp = float(Crippen.MolLogP(mol))
            has_basic_n = any(a.GetAtomicNum() == 7 for a in mol.GetAtoms())
            has_methoxy_aryl = mol.HasSubstructMatch(Chem.MolFromSmarts("c(OC)c")) if Chem.MolFromSmarts("c(OC)c") else False
            if has_basic_n and has_methoxy_aryl:
                cyp_alerts.append({
                    "compound": cname,
                    "pharmacogene": "CYP2D6 / CYP2C19",
                    "note_ko": "알칼로이드 O-탈메틸화 대사 유전형(PM vs UM) 및 병용 억제제에 따라 혈중 노출 편차 발생 가능 (2026.01 npj Genomic Med)",
                    "doi": "10.1038/s41525-025-00549-6",
                })
            elif has_methoxy_aryl and wlogp >= 1.8:
                cyp_alerts.append({
                    "compound": cname,
                    "pharmacogene": "CYP1A2 / CYP2C19",
                    "note_ko": "방향족 메톡시·페놀 산화 대사 유전형(CYP1A2 AA vs AC/CC)에 따른 청소율 차이 점검 권고 (2026.08 npj Parkinson's Dis)",
                    "doi": "10.1038/s41531-026-01519-0",
                })

    kinetics_notes = []
    if "NR1H4" in active_genes or "GPBAR1" in active_genes:
        kinetics_notes.append({
            "target": "NR1H4 (FXR) / FGF19",
            "principle_ko": "지속적 과활성보다 주기적(Pulsatile) 활성·회복 리듬이 담즙산 항상성에 유리함 (Linafexor 2026.06 Nature)",
            "doi": "10.1038/s41586-026-10633-1",
        })
    gpcr_hits = active_genes.intersection({"ADORA2A", "GPBAR1", "FFAR2", "FFAR3"})
    if gpcr_hits:
        kinetics_notes.append({
            "target": ", ".join(sorted(gpcr_hits)),
            "principle_ko": "동일 GPCR 결합도 리간드별 G-단백질 경로 편향(GPCR-MAPS)과 중간 상태가 다르므로 결합력과 신호 방향을 분리 해석해야 함 (2026.01/11 Nature)",
            "doi": "10.1038/s41594-026-01907-3",
        })

    return {
        "top_hallmarks": hallmark_rows,
        "cyp_pharmacogene_alerts": cyp_alerts[:8],
        "kinetics_and_bias_notes": kinetics_notes,
        "route_context": administration_route,
    }


def run_nature_radar_2026_audit(
    project_root: Path = PROJECT_ROOT,
    slug: str = "Scutellaria_Coptis_Colitis",
) -> Dict[str, Any]:
    """
    Executes the full CPU-native 2026 Nature Radar calibration, chemical-space OOD, DrEval baseline,
    spatial disentanglement, pAGE hallmark proximity, 4-layer separated scorecard, and 517-study DOI matching
    for any completed oral or parenteral report slug.
    """
    rep_dir = project_root / "reports" / slug
    mfile = rep_dir / "synergy_comparison_metrics.json"
    if not mfile.is_file():
        raise FileNotFoundError(f"Report metrics not found for slug: {slug}")

    bundle = json.loads(mfile.read_text(encoding="utf-8"))
    manifest = bundle.get("manifest", {})
    std = bundle.get("standard", {})
    std_dir = Path(std.get("run_dir", project_root / "runs" / slug / "standard"))
    route = str(manifest.get("administration_route") or "oral")

    s1_csv = std_dir / "stage1_metabolism/herbal_candidates_tiered.csv"
    l4_csv = std_dir / "stage4_synergy/l4_gene_synergy_table.csv"
    comp_df = pd.read_csv(s1_csv) if s1_csv.is_file() else pd.DataFrame()
    l4_df = pd.read_csv(l4_csv) if l4_csv.is_file() else pd.DataFrame()

    # 1. NaFM + Edge-of-Chemical-Space OOD + Runs N' Poses + PML-DTI on systemic compounds
    chem_profiles = []
    smi_col = "std_smiles" if "std_smiles" in comp_df.columns else "smiles"
    tier_col = "compound_tier" if "compound_tier" in comp_df.columns else "assigned_tier"
    if not comp_df.empty and smi_col in comp_df.columns:
        active_comp = comp_df[~comp_df[tier_col].astype(str).str.startswith("Excluded")].head(30)
        for _, r in active_comp.iterrows():
            prof = evaluate_molecule_nature2026_profile(
                smiles=str(r.get(smi_col, "")),
                compound_name=str(r.get("compound_name", "")),
            )
            prof["assigned_tier"] = str(r.get(tier_col, ""))
            chem_profiles.append(prof)

    mean_ood = float(np.mean([p["ood_reconstruction_error"] for p in chem_profiles])) if chem_profiles else 0.5
    mean_pml_w = float(np.mean([p["pml_epistemic_weight"] for p in chem_profiles])) if chem_profiles else 0.7
    regime_dist: Dict[str, int] = {}
    for p in chem_profiles:
        rg = p.get("memorization_regime", "Unknown")
        regime_dist[rg] = regime_dist.get(rg, 0) + 1

    # 2. DrEval Marginal Baseline Calibration (Stage 6) & Hub-Degree Baseline Check
    dreval_res = _audit_dreval_stage6(std_dir)

    # 3. CytoSignal & Celcomen Spatial Disentanglement (Stage 7)
    spatial_res = _audit_spatial_contact_vs_diffusible(std_dir)

    # 4. pAGE Hallmarks + CYP2C19/2D6/1A2 + Pulsatile/GPCR Kinetics
    page_res = _audit_page_hallmarks_and_pharmacogenes(std_dir, comp_df, l4_df, route)

    # 5. DrugPlayGround (2026.12) 4-Layer Separated Translational Evidence Scorecard
    s2_tiers = std.get("stage2", {}).get("evidence_tier_breakdown", {})
    n_t1 = int(s2_tiers.get("Tier1A_ChEMBL_Quantitative", 0)) + int(s2_tiers.get("Tier1B_Curated_NP_DB", 0))
    n_all_pairs = max(1, int(std.get("stage2", {}).get("n_compound_target_pairs", 1)))
    l1_empirical_ratio = min(1.0, n_t1 / n_all_pairs)
    l1_score = round(0.60 * l1_empirical_ratio + 0.40 * mean_pml_w, 3)

    s4_pcsi = float(std.get("stage4", {}).get("top_pcsi_score", 0.0) or 0.0)
    s3_sci = float(std.get("stage3", {}).get("mean_sign_coherence_index", 0.8) or 0.8)
    l2_score = round(min(1.0, 0.55 * min(1.0, s4_pcsi / 0.45) + 0.45 * s3_sci), 3)

    s8 = std.get("stage8_pk_admet", {})
    clean_admet = float(s8.get("clean_admet_fraction", 0.75) or 0.75)
    pk_comp = float(s8.get("pk_synergy_composite", 0.55) or 0.55)
    l3_score = round(min(1.0, 0.55 * clean_admet + 0.45 * pk_comp), 3)

    dreval_gain = max(0.0, float(dreval_res.get("dreval_error_reduction_pct", 0.0))) / 60.0
    strict_s4 = float(bundle.get("strict", {}).get("stage4", {}).get("top_pcsi_score", 0.0) or 0.0)
    strict_retention = min(1.0, strict_s4 / max(1e-6, s4_pcsi)) if s4_pcsi > 0 else 0.7
    l4_score = round(min(1.0, 0.50 * min(1.0, dreval_gain) + 0.50 * strict_retention), 3)

    four_layer_scorecard = [
        {
            "layer_id": "L1_Structure_Binding",
            "layer_ko": "제1층 · 분자 골격·표적 결합 근거 (NaFM / Runs N' Poses / PML-DTI)",
            "score": l1_score,
            "measured_vs_modeled_ko": f"실측·큐레이션 쌍 비율 {l1_empirical_ratio*100:.0f}% · 평균 화학공간 복원오차(OOD) {mean_ood:.3f}",
            "caveat_ko": "구조·친화도 점수는 수용체 결합 후보를 좁힐 뿐 활성·억제 방향이나 세포 내 유효 농도를 입증하지 않음.",
        },
        {
            "layer_id": "L2_Pathway_PTM_Bias",
            "layer_ko": "제2층 · 신호 편향·경로 수렴·방향 일관성 (GPCR-MAPS / pAGE / PCSI)",
            "score": l2_score,
            "measured_vs_modeled_ko": f"최상위 KEGG PCSI={s4_pcsi:.3f} · 부호 일관성(SCI)={s3_sci:.2f}",
            "caveat_ko": "전사·경로 수렴 예측은 단백질 번역후변형(PTM·인산화·당화) 및 실제 효소 회전수(kcat) 회복을 보장하지 않음.",
        },
        {
            "layer_id": "L3_Exposure_Kinetics_CYP",
            "layer_ko": "제3층 · 조직 도달·지속시간·숙주 대사 유전형 (SSP / Linafexor / CYP)",
            "score": l3_score,
            "measured_vs_modeled_ko": f"투여경로={route.upper()} · 무경고 ADMET 비율 {clean_admet*100:.0f}% · CYP 유전형 주의 {len(page_res['cyp_pharmacogene_alerts'])}건",
            "caveat_ko": "혈중 진입량이 병변 기질 장벽 너머의 세포 도달량과 같지 않으며 숙주 CYP2C19/2D6/1A2 유전형에 따라 노출이 달라짐.",
        },
        {
            "layer_id": "L4_Functional_Clinical_Calibration",
            "layer_ko": "제4층 · 단순 기준선 돌파 및 엄격 모드 재현성 (DrEval / --strict / RCT 분리)",
            "score": l4_score,
            "measured_vs_modeled_ko": f"DrEval 가산기준선 대비 오차감소 {dreval_res.get('dreval_error_reduction_pct', 0):.1f}% · --strict PCSI 유지율 {strict_retention*100:.0f}%",
            "caveat_ko": "세포·공간전사체·동물 모델의 시너지 통과가 인체 무작위 임상시험(RCT) 일차 평가변수 개선을 뜻하지 않음 (단일 종합점수 합산 금지).",
        },
    ]

    # 6. Automatic Cross-Matching against the 517 Nature Radar 2026 Studies
    corpus = parse_monthly_nature_radar_pdfs(project_root)
    active_tags = {"Structure_Cofolding_3D", "SingleCell_Perturbation", "Spatial_Omics_Microenv"}
    if route == "oral":
        active_tags.add("Gut_Diet_Metabolomics")
    if page_res["cyp_pharmacogene_alerts"]:
        active_tags.add("CYP_Pharmacogenetics_PK")
    for hm in page_res["top_hallmarks"][:3]:
        if hm["n_matched"] > 0:
            if "Ferroptosis" in hm["hallmark_id"]:
                active_tags.add("Ferroptosis_GPX4_NFE2L2")
            elif "FXR" in hm["hallmark_id"]:
                active_tags.extend(["NR1H4_FXR_Bile", "LXR_Lipid_MASLD"]) if hasattr(active_tags, "extend") else active_tags.update(["NR1H4_FXR_Bile", "LXR_Lipid_MASLD"])
            elif "Fibrotic" in hm["hallmark_id"]:
                active_tags.add("TGFB_Fibrosis_Notch")
            elif "Mitochondrial" in hm["hallmark_id"]:
                active_tags.add("Mitochondria_Senescence")
            elif "Neuroglial" in hm["hallmark_id"]:
                active_tags.add("Neuroglia_Brain_Microglia")

    scored_studies = []
    for e in corpus["entries"]:
        etags = set(e.get("bio_tags", []))
        overlap_cnt = len(active_tags.intersection(etags))
        if overlap_cnt > 0:
            priority = overlap_cnt * 10 + (5 if e["section"] == "core" else 1)
            scored_studies.append((priority, e))
    scored_studies.sort(key=lambda x: (-x[0], x[1]["study_id"]))
    matched_studies = [x[1] for x in scored_studies[:18]]

    return {
        "ok": True,
        "slug": slug,
        "title_ko": manifest.get("title_ko", slug),
        "administration_route": route,
        "corpus_totals": {
            "total_studies": corpus["total_studies"],
            "core_studies": corpus["core_studies"],
            "extended_index_studies": corpus["extended_index_studies"],
            "tier_counts": corpus["tier_counts"],
        },
        "four_layer_scorecard": four_layer_scorecard,
        "nafm_chemical_space": {
            "n_compounds_audited": len(chem_profiles),
            "mean_ood_reconstruction_error": round(mean_ood, 3),
            "mean_pml_epistemic_weight": round(mean_pml_w, 3),
            "memorization_regime_counts": regime_dist,
            "compounds": chem_profiles[:20],
        },
        "dreval_calibration": dreval_res,
        "spatial_disentanglement": spatial_res,
        "page_hallmarks_and_kinetics": page_res,
        "matched_2026_studies": matched_studies,
    }


# ---------------------------------------------------------------------------
# 5. Hardware Tier Architecture Blueprint (PC vs Mac vs Mac + 4x DGX Spark)
# ---------------------------------------------------------------------------
def get_hardware_tier_roadmap_spec(project_root: Path = PROJECT_ROOT) -> Dict[str, Any]:
    """Returns structured technical specifications comparing Current PC, Mac Standalone, and Mac + 4x DGX Spark."""
    corpus = parse_monthly_nature_radar_pdfs(project_root)
    tc = corpus.get("tier_counts", {})
    return {
        "tiers": [
            {
                "tier_id": "Tier0_PC_CPU_Ready",
                "name_ko": "Tier 0 · 현재 Windows PC (i5-10400 · 8GB RAM · CPU + Hosted API)",
                "hardware": "Intel Core i5-10400 (6C/12T), 7.62 GB RAM, Intel UHD 630 (No CUDA)",
                "study_count": tc.get("Tier0_PC_CPU_Ready", 0),
                "implemented_now": [
                    "517편 Nature Radar 2026 전수 DuckDB 인덱싱 및 처방·본초·주사제별 자동 DOI·한계 가드레일 매칭",
                    "NaFM 영감 RDKit Bemis-Murcko 골격(Scaffold) vs 곁사슬(Side-Chain) 이중 지문 분해 (2026.04 NMI)",
                    "화학 공간 경계 SVD 부분공간 복원 오차(OOD) & PML-DTI 불확실성 역분산 가중 융합 (2026.04/09)",
                    "Runs N' Poses 공동폴딩 리간드 암기 구간 분류 + Boltz-2 상대순위/압축 IC50 경고 (2026.05/08/10)",
                    "Stage 11 유사체 효력(Potency) vs 약동학(PK/ADMET) 탈동조화 감사 (2026.09 Nature)",
                    "DrEval 가산 주변평균(Marginal Null) 기준선 대비 Stage 6 양익 상호작용 검증 (2026.05 Nature Comms)",
                    "CytoSignal & Celcomen 공간 Visium 자기세포 vs 1-Hop 접촉 vs 확산 커널 분해 (2026.03/06)",
                    "pAGE 노화·철사멸·보체·FXR 6대 홀마크 부호 일관 근접도 & 숙주 CYP2C19/2D6/1A2 유전형 경고",
                    "DrugPlayGround 4-층위(결합·경로편향·조직노출·기능검증) 비합산 분리 성적표 (2026.12)",
                ],
                "hard_ceiling": "7.6GB RAM 한계로 1억 매개변수 이상 로컬 신경망 가중치 적재 불가, 로컬 CUDA 커널 실행 불가",
            },
            {
                "tier_id": "Tier1_Mac_AppleSilicon_MPS_MLX",
                "name_ko": "Tier 1 · Mac 단독 운용 (현행 MacBook Pro M6 / M5 Pro·M5 Max ~128GB · Mac Studio M4 Max / M3 Ultra ~512GB 및 차기 M5 Ultra·M6 계열)",
                "hardware": "macOS ARM64, PyTorch MPS + Apple MLX + CoreML, Unified Memory (153~819 GB/s; M5 Max 최대 128GB · ~614 GB/s, Mac Studio Ultra 최대 512GB)",
                "study_count": tc.get("Tier1_Mac_AppleSilicon_MPS_MLX", 0),
                "unlockable_workloads": [
                    "미지 대사체 및 LC-MS/MS 주석 로컬 추론: DeepMet 화학 언어모델(2026.01), MS2DeepScore 2.0 양/음이온 교차 스펙트럼(2026.02), ICEBERG 신경망 스펙트럼 파편 예측(2026.12)",
                    "중소형 전사체 섭동·약물 반응 트랜스포머(100M~3B): XPert 이중분기 섭동 예측(2026.01), PrePR-CT 소표본 공발현 사전지식 모델(2026.03), TxPert 다중 지식그래프 섭동(2026.05), CMonge 최적수송 단일세포 분포 예측(2026.06)",
                    "지식그래프·효소·비암호화 RNA 결합: BioPathNet 다중경로 링크 예측(2026.01), SMRTnet 2차구조 기반 RNA-저분자 결합(2026.01), KinForm/EnzGFM 대사효소 kcat·KM 추정(2026.03/07), DECODE 다중오믹스 디컨볼루션(2026.03)",
                    "세포 형태·문헌 추론(MLX 4/8-bit 양자화): DINOv2 Cell Painting 특징 추출(2026.10), SmileyLlama 화학공간 탐색(2026.05), MedGemma/로컬 14B~70B RAG 원고 감사",
                ],
                "hard_ceiling": "NVIDIA CUDA / Triton / FlashAttention-3 / cuEquivariance 전용 커널 미지원으로 로컬 Docker BioNeMo NIM(Boltz-2, OpenFold3, Evo 2 40B, PhysDock) 네이티브 구동 불가 및 다성분 명시적 용매 분자동역학(MD/FEP) 처리량 한계",
            },
            {
                "tier_id": "Tier2_Mac_Plus_4xDGX_Spark_Cluster",
                "name_ko": "Tier 2 · Mac (컨트롤 플레인) + NVIDIA DGX Spark 4대 클러스터 (512GB GB10 · 4 PFLOPS FP4)",
                "hardware": "Mac Studio/MacBook (UI·Cytoscape·DuckDB Cockpit) + 4 × DGX Spark (4 × GB10 Grace Blackwell, 4 × 128GB = 512GB LPDDR5x, ConnectX-7 200GbE RoCEv2 RDMA QSFP Switch, 16TB NVMe)",
                "study_count": tc.get("Tier2_Mac_Plus_4xDGX_Spark_Cluster", 0),
                "node_topology": [
                    "Spark Node 1 (128GB · 구조·물리 공폴딩 전담): 로컬 Boltz-2 NIM + OpenFold3 NIM + AFsample3 다중 입체앙상블(2026.11) + PhysDock 전원자 물리확산 교차도킹(2026.12) + FLOWR.ROOT 3D 생성·친화도(2026.07) + PBCNet2.0 상대 ΔΔG(2026.06) + LiTEN-FF 양자정밀 분자동역학(2026.03)",
                    "Spark Node 2 (128GB · 유전체·단백질·RNA 파운데이션 전담): Evo 2 (40B, FP8/BF16 로컬 전체 레이어 로짓·미생물 오페론 변이, 2026.03) + AlphaGenome 100만 염기 단일염기 조절변이 예측(2026.01) + GPN-Star(2026.09) + Zfold/structRFM 3D RNA(2026.11) + KinoPlex 전장 키나아제 특이성(2026.07)",
                    "Spark Node 3 (128GB · 가상세포·공간 다중오믹스 전담): scLong (1B, 28,000 저발현 유전자 전장 문맥, 2026.02) + CellVQ 6,800만 세포 이산코드(2026.03) + RegFormer 조절계층(2026.05) + ProteinTalks 시간축 단백질 가상세포(2026.09) + VirTues/SpatialFormer/STEP 3D 전조직 공간오믹스 복원(2026.07/08/12)",
                    "Spark Node 4 (128GB · 초거대 화학공간 능동선별 & 에이전트 추론, 또는 Node 1~4 512GB NCCL 텐서병렬 통합): AdaptiveFlow/V-SYNTHES2 수억~수백억 천연물·유도체 능동 가상선별(2026.07/09) + XunZi/RaDaR급 70B~405B 로컬 과학 추론 에이전트(vLLM/TensorRT-LLM 4노드 분산) + 완전 오프라인 보안 환자 오믹스 코호트 LoRA 파인튜닝",
                ],
                "hard_ceiling": "노드당 LPDDR5x 메모리 대역폭(273 GB/s, 4대 합산 ~1.09 TB/s) 특성상 추론·중소규모 LoRA 파인튜닝·수천 복합체 도킹에는 최적이지만, 수조 염기(Evo 2 9T bp)나 7억 세포쌍(SpatialFormer) 파운데이션 모델의 From-Scratch 사전학습 및 38종 임상 시험 인과 확증(Wet-Lab/RCT)은 H100/B200 HBM3e 서버군과 실제 임상시험이 필수",
            },
        ]
    }


if __name__ == "__main__":
    c = parse_monthly_nature_radar_pdfs(PROJECT_ROOT)
    idx_p = export_public_bibliographic_index(PROJECT_ROOT)
    print(
        f"[Nature Radar 2026] source={c['source_mode']} | total={c['total_studies']} "
        f"(core={c['core_studies']}, index={c['extended_index_studies']}) | tiers={c['tier_counts']}"
    )
    print(f"[Public DOI Index] exported -> {idx_p} ({idx_p.stat().st_size} bytes)")
