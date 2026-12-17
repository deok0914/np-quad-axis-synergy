"""
Stage 2: Tiered Systemic Target Mapping Pipeline.
Integrates:
  - Tier1A_ChEMBL_Quantitative (ChEMBL REST API + disk cache + curated ChEMBL active mirror)
  - Tier1B_Curated_NP_DB (HERB 2.0 + TM-MC 2.0 literature targets)
  - Tier2_Tanimoto_Similarity (ECFP4 Morgan Tanimoto >= threshold with hub-promiscuity damping;
    excluded automatically in --strict mode)
"""

from __future__ import annotations

import argparse
import json
import logging
import math
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

import numpy as np
import pandas as pd
import requests
from rdkit import Chem, DataStructs, RDLogger

try:
    from rdkit.Chem import rdFingerprintGenerator
    _MORGAN_GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
except Exception:
    _MORGAN_GEN = None
    from rdkit.Chem import AllChem

from herbal_gut_metabolism_pipeline import standardize_smiles

RDLogger.DisableLog("rdApp.*")
logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("stage2_target_mapping")


@dataclass
class TargetMappingConfig:
    include_compound_tiers: Set[str] = field(
        default_factory=lambda: {
            "Tier1_Empirical_Blood",
            "Tier1_Marker_Bioavailable",
            "Tier2_Gut_Metabolite_Active",
            "Tier2_Parent_Bioavailable",
            "Tier1_Parenteral_Direct_Systemic",
            "Tier2_Plasma_Esterase_Metabolite",
        }
    )
    use_chembl_api: bool = False
    chembl_base_url: str = "https://www.ebi.ac.uk/chembl/api/data"
    cache_dir: Path = Path("./data/cache/chembl_cache")
    chembl_ref_csv: Path = Path("./data/raw/curated_db/chembl_reference_actives.csv")
    herb2_csv: Path = Path("./data/raw/curated_db/herb2_targets.csv")
    tmmc2_csv: Path = Path("./data/raw/curated_db/tmmc2_targets.csv")
    request_sleep_sec: float = 0.15
    timeout_sec: int = 15
    min_pchembl_exact: float = 6.0
    standard_types: Tuple[str, ...] = ("IC50", "Ki", "Kd", "EC50")
    binding_assay_only: bool = True
    target_organism: str = "Homo sapiens"
    allowed_target_types: Set[str] = field(default_factory=lambda: {"SINGLE PROTEIN"})
    run_similarity_prediction: bool = True
    similarity_only_when_tier1_lt: Optional[int] = None
    similarity_threshold_pct: int = 65
    max_similar_neighbors: int = 15
    min_pchembl_similarity: float = 6.0
    min_similarity_pred_score: float = 0.25
    allow_inchikey14_fallback: bool = True
    strict_mode: bool = False
    use_bionemo_3d: bool = False
    bionemo_top_k: int = 8
    administration_route: str = "oral"


def _calc_ecfp4(smiles: str) -> Any:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    if _MORGAN_GEN is not None:
        return _MORGAN_GEN.GetFingerprint(mol)
    return AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048)


def _fetch_chembl_online_cached(inchikey: str, cfg: TargetMappingConfig) -> List[Dict[str, Any]]:
    cfg.cache_dir.mkdir(parents=True, exist_ok=True)
    cache_file = cfg.cache_dir / f"{inchikey}.json"
    if cache_file.is_file():
        try:
            return json.loads(cache_file.read_text(encoding="utf-8"))
        except Exception:
            pass
    if not cfg.use_chembl_api:
        return []

    records: List[Dict[str, Any]] = []
    try:
        mol_url = f"{cfg.chembl_base_url}/molecule.json?molecule_structures__standard_inchi_key={inchikey}"
        r = requests.get(mol_url, timeout=cfg.timeout_sec)
        if r.status_code == 200:
            mols = r.json().get("molecules", [])
            if mols:
                cid = mols[0].get("molecule_chembl_id")
                act_url = (
                    f"{cfg.chembl_base_url}/activity.json?molecule_chembl_id={cid}"
                    f"&pchembl_value__gte={cfg.min_pchembl_exact}&target_organism=Homo%20sapiens&limit=50"
                )
                time.sleep(cfg.request_sleep_sec)
                ar = requests.get(act_url, timeout=cfg.timeout_sec)
                if ar.status_code == 200:
                    for act in ar.json().get("activities", []):
                        if cfg.binding_assay_only and act.get("assay_type") not in ("B", "F"):
                            continue
                        if act.get("standard_type") not in cfg.standard_types:
                            continue
                        gname = act.get("target_pref_name") or ""
                        pval = float(act.get("pchembl_value") or 0.0)
                        if gname and pval >= cfg.min_pchembl_exact:
                            records.append({
                                "gene_symbol": str(gname).split()[0].upper(),
                                "target_name": str(gname),
                                "pchembl_equiv": pval,
                                "regulation_sign": -1,
                                "pmid": str(act.get("document_chembl_id") or "ChEMBL_API"),
                            })
        cache_file.write_text(json.dumps(records, ensure_ascii=False, indent=2), encoding="utf-8")
    except Exception as exc:
        logger.warning("ChEMBL REST 조회 생략/폴백 (%s): %s", inchikey, exc)
    return records


def _prepare_curated_df(csv_path: Path) -> pd.DataFrame:
    if not csv_path.is_file():
        return pd.DataFrame()
    df = pd.read_csv(csv_path)
    if df.empty:
        return df
    iks: List[str] = []
    ik14s: List[str] = []
    std_smis: List[str] = []
    for smi in df["smiles"].astype(str):
        st = standardize_smiles(smi)
        iks.append(str(st["inchikey"]) if st else "")
        ik14s.append(str(st["inchikey_14"]) if st else "")
        std_smis.append(str(st["std_smiles"]) if st else smi)
    df = df.copy()
    df["inchikey"] = iks
    df["inchikey_14"] = ik14s
    df["std_smiles"] = std_smis
    return df


def run_stage2_pipeline(
    stage1_csv: Path,
    out_dir: Path,
    cfg: Optional[TargetMappingConfig] = None,
) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, Any]]:
    cfg = cfg or TargetMappingConfig()
    out_dir.mkdir(parents=True, exist_ok=True)

    cand_df = pd.read_csv(stage1_csv)
    sys_cands = cand_df[cand_df["compound_tier"].isin(cfg.include_compound_tiers)].copy()
    logger.info(
        "Stage 2 시작 (strict=%s) | 전신 후보 성분: %d / 전체 %d",
        cfg.strict_mode, len(sys_cands), len(cand_df),
    )

    chembl_ref = _prepare_curated_df(cfg.chembl_ref_csv)
    herb2_df = _prepare_curated_df(cfg.herb2_csv)
    tmmc2_df = _prepare_curated_df(cfg.tmmc2_csv)

    if str(cfg.administration_route).strip().lower() in ("injectable", "parenteral"):
        from parenteral_extraction_engine import PARENTERAL_INTACT_CURATED_TARGETS

        p_cols = ["source_db", "compound_name", "smiles", "gene_symbol", "target_name", "pchembl_equiv", "regulation_sign", "pmid"]
        p_raw = pd.DataFrame(PARENTERAL_INTACT_CURATED_TARGETS, columns=p_cols)
        iks, ik14s, ssmis = [], [], []
        for smi in p_raw["smiles"].astype(str):
            st = standardize_smiles(smi)
            iks.append(str(st["inchikey"]) if st else "")
            ik14s.append(str(st["inchikey_14"]) if st else "")
            ssmis.append(str(st["std_smiles"]) if st else smi)
        p_raw["inchikey"] = iks
        p_raw["inchikey_14"] = ik14s
        p_raw["std_smiles"] = ssmis
        chembl_ref = pd.concat([chembl_ref, p_raw[p_raw["source_db"] == "ChEMBL_Ref"]], ignore_index=True)
        herb2_df = pd.concat([herb2_df, p_raw[p_raw["source_db"] == "HERB2.0"]], ignore_index=True)
        tmmc2_df = pd.concat([tmmc2_df, p_raw[p_raw["source_db"] == "TMMC2.0"]], ignore_index=True)

    # Precompute reference fingerprints & target promiscuity counts for Tier2 similarity prediction
    ref_fps: List[Tuple[str, str, Any, pd.DataFrame]] = []
    target_ligand_degree: Dict[str, int] = {}
    if not chembl_ref.empty:
        for g, ggrp in chembl_ref.groupby("gene_symbol"):
            target_ligand_degree[str(g)] = int(ggrp["inchikey_14"].nunique())
        for ik14, lgrp in chembl_ref.groupby("inchikey_14"):
            if not ik14:
                continue
            smi0 = str(lgrp.iloc[0]["std_smiles"])
            cname0 = str(lgrp.iloc[0]["compound_name"])
            fp = _calc_ecfp4(smi0)
            if fp is not None:
                ref_fps.append((str(ik14), cname0, fp, lgrp))

    evidence_rows: List[Dict[str, Any]] = []

    def _match_table(tbl: pd.DataFrame, ik: str, ik14: str, cname: str) -> pd.DataFrame:
        if tbl.empty:
            return tbl
        m = tbl[tbl["inchikey"] == ik]
        if m.empty and cfg.allow_inchikey14_fallback and ik14:
            m = tbl[tbl["inchikey_14"] == ik14]
        if m.empty:
            m = tbl[tbl["compound_name"].astype(str).str.lower() == cname.lower()]
        return m

    tier_weight_mult = {
        "Tier1_Empirical_Blood": 1.00,
        "Tier1_Parenteral_Direct_Systemic": 1.00,
        "Tier1_Marker_Bioavailable": 0.94,
        "Tier2_Gut_Metabolite_Active": 0.90,
        "Tier2_Plasma_Esterase_Metabolite": 0.90,
        "Tier2_Parent_Bioavailable": 0.86,
    }

    for _, crow in sys_cands.iterrows():
        cname = str(crow["compound_name"])
        ik = str(crow["inchikey"])
        ik14 = str(crow["inchikey_14"])
        smi = str(crow["std_smiles"])
        ctier = str(crow["compound_tier"])
        eff_mg = float(crow.get("effective_mg_g", 15.0))
        mw_val = max(float(crow.get("MW", 300.0)), 100.0)
        # Quantitative Hill dose-occupancy factor (molar exposure M = eff_mg / MW * 100)
        molar_idx = (eff_mg / mw_val) * 100.0
        hill_occ = 0.68 + 0.44 * ((molar_idx ** 0.75) / ((molar_idx ** 0.75) + (5.0 ** 0.75)))
        cmult = tier_weight_mult.get(ctier, 0.85) * hill_occ
        n_tier1_hits = 0

        # 1. Tier1A: ChEMBL Quantitative (local reference + optional online cached API)
        m_chembl = _match_table(chembl_ref, ik, ik14, cname)
        for _, trow in m_chembl.iterrows():
            pval = float(trow.get("pchembl_equiv", 6.5))
            if pval < cfg.min_pchembl_exact:
                continue
            base_prob = min(0.97, max(0.55, 0.55 + 0.14 * (pval - 5.5)))
            evidence_rows.append({
                "compound_name": cname,
                "inchikey": ik,
                "compound_tier": ctier,
                "gene_symbol": str(trow["gene_symbol"]).strip().upper(),
                "target_name": str(trow.get("target_name", trow["gene_symbol"])),
                "evidence_tier": "Tier1A_ChEMBL_Quantitative",
                "source_db": "ChEMBL",
                "pchembl_value": round(pval, 2),
                "tanimoto_similarity": 1.0,
                "regulation_sign": int(trow.get("regulation_sign", -1)),
                "calibrated_prob": round(base_prob * cmult, 4),
                "pmid": str(trow.get("pmid", "")),
            })
            n_tier1_hits += 1

        for orec in _fetch_chembl_online_cached(ik, cfg):
            pval = float(orec["pchembl_equiv"])
            base_prob = min(0.97, max(0.55, 0.55 + 0.14 * (pval - 5.5)))
            evidence_rows.append({
                "compound_name": cname,
                "inchikey": ik,
                "compound_tier": ctier,
                "gene_symbol": str(orec["gene_symbol"]).upper(),
                "target_name": str(orec["target_name"]),
                "evidence_tier": "Tier1A_ChEMBL_Quantitative",
                "source_db": "ChEMBL_API",
                "pchembl_value": round(pval, 2),
                "tanimoto_similarity": 1.0,
                "regulation_sign": int(orec.get("regulation_sign", -1)),
                "calibrated_prob": round(base_prob * cmult, 4),
                "pmid": str(orec.get("pmid", "")),
            })
            n_tier1_hits += 1

        # 2. Tier1B: Curated NP Literature DBs (HERB 2.0 & TM-MC 2.0)
        for db_label, db_df in [("HERB2.0", herb2_df), ("TMMC2.0", tmmc2_df)]:
            m_lit = _match_table(db_df, ik, ik14, cname)
            for _, trow in m_lit.iterrows():
                pval = float(trow.get("pchembl_equiv", 6.3))
                base_prob = 0.76
                evidence_rows.append({
                    "compound_name": cname,
                    "inchikey": ik,
                    "compound_tier": ctier,
                    "gene_symbol": str(trow["gene_symbol"]).strip().upper(),
                    "target_name": str(trow.get("target_name", trow["gene_symbol"])),
                    "evidence_tier": "Tier1B_Curated_NP_DB",
                    "source_db": db_label,
                    "pchembl_value": round(pval, 2),
                    "tanimoto_similarity": 1.0,
                    "regulation_sign": int(trow.get("regulation_sign", -1)),
                    "calibrated_prob": round(base_prob * cmult, 4),
                    "pmid": str(trow.get("pmid", "")),
                })
                n_tier1_hits += 1

        # 3. Tier2: ECFP4 Tanimoto Similarity Prediction (Skipped in --strict mode!)
        allow_sim = (
            cfg.run_similarity_prediction
            and (not cfg.strict_mode)
            and (cfg.similarity_only_when_tier1_lt is None or n_tier1_hits < cfg.similarity_only_when_tier1_lt)
        )
        if allow_sim and ref_fps:
            q_fp = _calc_ecfp4(smi)
            if q_fp is not None:
                thresh = cfg.similarity_threshold_pct / 100.0
                sim_hits: List[Tuple[float, str, pd.DataFrame]] = []
                for ref_ik14, ref_name, r_fp, lgrp in ref_fps:
                    if ref_ik14 == ik14:
                        continue
                    sim = float(DataStructs.TanimotoSimilarity(q_fp, r_fp))
                    if sim >= thresh:
                        sim_hits.append((sim, ref_name, lgrp))
                sim_hits.sort(key=lambda x: x[0], reverse=True)
                for sim, ref_name, lgrp in sim_hits[: cfg.max_similar_neighbors]:
                    for _, trow in lgrp.iterrows():
                        pval = float(trow.get("pchembl_equiv", 6.2))
                        if pval < cfg.min_pchembl_similarity:
                            continue
                        gsym = str(trow["gene_symbol"]).strip().upper()
                        deg = target_ligand_degree.get(gsym, 1)
                        hub_penalty = 1.0 / math.sqrt(1.0 + 0.15 * max(0, deg - 3))
                        potency_factor = min(1.0, max(0.45, (pval - 5.0) / 2.5))
                        pred_prob = 0.62 * sim * potency_factor * hub_penalty * cmult
                        if pred_prob < cfg.min_similarity_pred_score:
                            continue
                        evidence_rows.append({
                            "compound_name": cname,
                            "inchikey": ik,
                            "compound_tier": ctier,
                            "gene_symbol": gsym,
                            "target_name": str(trow.get("target_name", gsym)),
                            "evidence_tier": "Tier2_Tanimoto_Similarity",
                            "source_db": f"ECFP4_Sim({ref_name}:{sim:.2f})",
                            "pchembl_value": round(pval, 2),
                            "tanimoto_similarity": round(sim, 3),
                            "regulation_sign": int(trow.get("regulation_sign", -1)),
                            "calibrated_prob": round(pred_prob, 4),
                            "pmid": str(trow.get("pmid", "")),
                        })

    ev_df = pd.DataFrame(evidence_rows)
    if ev_df.empty:
        comp_target_df = pd.DataFrame(columns=[
            "compound_name", "inchikey", "compound_tier", "gene_symbol", "target_name",
            "best_evidence_tier", "evidence_sources", "max_pchembl", "max_tanimoto",
            "regulation_sign", "pair_prob", "pmids",
        ])
        gene_df = pd.DataFrame(columns=[
            "gene_symbol", "target_name", "systemic_prob", "systemic_signed_score",
            "best_evidence_tier", "n_compounds", "supporting_compounds", "pmids",
        ])
    else:
        # Fuse multiple evidence records for the same (compound, gene) via Noisy-OR
        tier_rank = {
            "Tier1A_ChEMBL_Quantitative": 1,
            "Tier1B_Curated_NP_DB": 2,
            "Tier2_Tanimoto_Similarity": 3,
        }
        pair_rows: List[Dict[str, Any]] = []
        for (cname, ik, gsym), grp in ev_df.groupby(["compound_name", "inchikey", "gene_symbol"], sort=False):
            probs = np.clip(grp["calibrated_prob"].to_numpy(dtype=float), 0.0, 0.99)
            fused_p = float(1.0 - np.prod(1.0 - probs))
            best_tier = sorted(grp["evidence_tier"].unique(), key=lambda t: tier_rank.get(t, 9))[0]
            sign_val = int(np.sign((grp["regulation_sign"] * grp["calibrated_prob"]).sum()) or -1)
            pmids = ";".join(sorted({p for p in grp["pmid"].astype(str) if p and p != "nan"}))
            pair_rows.append({
                "compound_name": cname,
                "inchikey": ik,
                "compound_tier": str(grp.iloc[0]["compound_tier"]),
                "gene_symbol": gsym,
                "target_name": str(grp.iloc[0]["target_name"]),
                "best_evidence_tier": best_tier,
                "evidence_sources": ";".join(sorted(set(grp["source_db"].astype(str)))),
                "max_pchembl": float(grp["pchembl_value"].max()),
                "max_tanimoto": float(grp["tanimoto_similarity"].max()),
                "regulation_sign": sign_val,
                "pair_prob": round(fused_p, 4),
                "pmids": pmids,
            })
        comp_target_df = pd.DataFrame(pair_rows).sort_values("pair_prob", ascending=False).reset_index(drop=True)

        # Optional NVIDIA BioNeMo Boltz-2 / RDKit ETKDGv3 3D Co-Folding Enrichment
        if cfg.use_bionemo_3d and not comp_target_df.empty:
            from bionemo_structural_engine import predict_target_ligand_3d_complex

            smi_lookup = dict(zip(sys_cands["inchikey"].astype(str), sys_cands["std_smiles"].astype(str)))
            modes: List[str] = []
            pic50_col: List[Optional[float]] = []
            contacts_col: List[int] = []
            for r_idx, prow in comp_target_df.iterrows():
                if r_idx < cfg.bionemo_top_k:
                    lsmi = smi_lookup.get(str(prow["inchikey"]), "")
                    if lsmi:
                        c3d = predict_target_ligand_3d_complex(
                            target_symbol=str(prow["gene_symbol"]),
                            ligand_smiles=lsmi,
                            compound_name=str(prow["compound_name"]),
                        )
                        modes.append(str(c3d.get("execution_mode", "")))
                        aff_pic50 = c3d.get("affinity", {}).get("pic50")
                        pic50_col.append(aff_pic50)
                        contacts_col.append(len(c3d.get("scene_3d", {}).get("contacts", [])))
                        if aff_pic50 is not None and float(aff_pic50) >= 5.5:
                            p3d = min(0.96, max(0.45, 0.50 + 0.12 * (float(aff_pic50) - 5.5)))
                            comp_target_df.at[r_idx, "pair_prob"] = round(
                                1.0 - (1.0 - float(prow["pair_prob"])) * (1.0 - 0.5 * p3d), 4
                            )
                        continue
                modes.append("not_screened")
                pic50_col.append(None)
                contacts_col.append(0)
            comp_target_df["bionemo_3d_mode"] = modes
            comp_target_df["bionemo_pic50"] = pic50_col
            comp_target_df["bionemo_3d_contacts"] = contacts_col

        # Aggregate across compounds to L4 Host Gene Systemic Score
        gene_rows: List[Dict[str, Any]] = []
        for gsym, grp in comp_target_df.groupby("gene_symbol", sort=False):
            probs = np.clip(grp["pair_prob"].to_numpy(dtype=float), 0.0, 0.99)
            sys_prob = float(1.0 - np.prod(1.0 - probs))
            signed_num = float((grp["regulation_sign"] * grp["pair_prob"]).sum())
            signed_den = float(grp["pair_prob"].sum()) + 1e-9
            sys_signed = round(sys_prob * (signed_num / signed_den), 4)
            best_tier = sorted(grp["best_evidence_tier"].unique(), key=lambda t: tier_rank.get(t, 9))[0]
            pmids = ";".join(sorted({p for s in grp["pmids"].astype(str) for p in s.split(";") if p}))
            gene_rows.append({
                "gene_symbol": gsym,
                "target_name": str(grp.iloc[0]["target_name"]),
                "systemic_prob": round(sys_prob, 4),
                "systemic_signed_score": sys_signed,
                "dominant_sign": 1 if sys_signed >= 0 else -1,
                "best_evidence_tier": best_tier,
                "n_compounds": int(grp["compound_name"].nunique()),
                "supporting_compounds": ";".join(sorted(grp["compound_name"].unique())),
                "pmids": pmids,
            })
        gene_df = pd.DataFrame(gene_rows).sort_values("systemic_prob", ascending=False).reset_index(drop=True)

    comp_csv = out_dir / "systemic_compound_targets.csv"
    gene_csv = out_dir / "systemic_gene_scores.csv"
    comp_target_df.to_csv(comp_csv, index=False)
    gene_df.to_csv(gene_csv, index=False)

    summary = {
        "strict_mode": cfg.strict_mode,
        "n_systemic_compounds_screened": len(sys_cands),
        "n_compound_target_pairs": len(comp_target_df),
        "n_systemic_genes": len(gene_df),
        "evidence_tier_breakdown": (
            comp_target_df["best_evidence_tier"].value_counts().to_dict() if not comp_target_df.empty else {}
        ),
        "compound_targets_csv": str(comp_csv),
        "gene_scores_csv": str(gene_csv),
    }
    (out_dir / "stage2_target_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    logger.info(
        "Stage 2 완료 (strict=%s): 화합물-표적 %d쌍 -> 숙주 전신 표적 %d 유전자",
        cfg.strict_mode, len(comp_target_df), len(gene_df),
    )
    return comp_target_df, gene_df, summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage 2: Tiered Systemic Target Mapping Pipeline")
    parser.add_argument("--stage1-csv", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--strict", action="store_true", help="Exclude Tier2 similarity predictions")
    parser.add_argument("--online-chembl", action="store_true", help="Enable live ChEMBL REST queries")
    parser.add_argument("--bionemo-3d", action="store_true", help="Run BioNeMo Boltz-2 / RDKit 3D co-folding on top hits")
    args = parser.parse_args()

    cfg = TargetMappingConfig(
        strict_mode=args.strict,
        use_chembl_api=args.online_chembl,
        use_bionemo_3d=args.bionemo_3d,
    )
    run_stage2_pipeline(args.stage1_csv, args.out_dir, cfg)


if __name__ == "__main__":
    main()
