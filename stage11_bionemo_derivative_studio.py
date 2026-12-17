"""
Stage 11 NVIDIA BioNeMo Natural Product Semi-Synthetic Derivative Studio
(`stage11_bionemo_derivative_studio.py`).

Implements the 5th BioNeMo integration point ("NP-Inspired NCE Lead Optimization"):
  - Live BioNeMo NIM Mode (`NGC_API_KEY` / `NVIDIA_API_KEY` present or `NIM_API_MODE=local`):
      * `MolMIM` NIM (`/v1/biology/nvidia/molmim/generate`, official `smi` + `CMA-ES` schema)
      * `GenMol` NIM (`/v1/biology/nvidia/genmol/generate`, official SAFE + string temperature/noise)
  - CPU-Safe RDKit Medicinal Chemistry Bioisostere Fallback Mode (when no API key is configured):
      * Executes curated Natural Product ADME/BBB SMIRKS transformations (phenolic O-methylation to
        block UGT glucuronidation, aromatic fluorination to block CYP soft-spots, catechol-to-benzodioxole
        shielding against PAINS redox cycling, aldehyde-to-amide Brenk detoxification, carboxylic prodrug
        amidation/esterification, and glycosidic sugar cleavage).
  - Evaluates all candidates with RDKit ECFP4 Tanimoto scaffold preservation, QED, TPSA, WLOGP,
    BBB CNS-MPO score, PAINS/Brenk structural alerts, and crisp 2D vector SVG chemical depictions.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import time
from typing import Any, Dict, List, Optional, Tuple

import requests
from rdkit import Chem, DataStructs
from rdkit.Chem import AllChem, Crippen, Descriptors, FilterCatalog, Lipinski, QED, rdFingerprintGenerator, rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D

_MORGAN_GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)

from bionemo_structural_engine import (
    _cache_get,
    _cache_put,
    get_bionemo_runtime_status,
    predict_target_ligand_3d_complex,
    resolve_bionemo_api_key,
)

# Initialize PAINS + Brenk FilterCatalog once (lightweight ~3 MB RAM)
_PAINS_PARAMS = FilterCatalog.FilterCatalogParams()
_PAINS_PARAMS.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
_PAINS_CATALOG = FilterCatalog.FilterCatalog(_PAINS_PARAMS)

_BRENK_PARAMS = FilterCatalog.FilterCatalogParams()
_BRENK_PARAMS.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
_BRENK_CATALOG = FilterCatalog.FilterCatalog(_BRENK_PARAMS)

# Curated Natural Product Medicinal Chemistry SMIRKS Library
NP_BIOISOSTERE_REACTIONS: List[Tuple[str, str, str]] = [
    (
        "Phenolic_O_Methylation",
        "페놀성 -OH 메틸화 (간 UGT 포합 대사 차단 · TPSA -11 Å²)",
        "[c:1][OX2H1]>>[c:1]OC",
    ),
    (
        "Catechol_Benzodioxole_Shield",
        "카테콜 → 벤조디옥솔 고리화 (퀴논 산화환원 PAINS 차단 · BBB 투과 향상)",
        "[c:1]([OX2H1]):[c:2]([OX2H1])>>[c:1]1OCO[c:2]1",
    ),
    (
        "Aromatic_CYP_Fluorination",
        "방향족 대사 취약점 플루오린 치환 (CYP3A4 산화 억제 · 막투과 향상)",
        "[cH1:1]:[c:2]([O,N,C])>>[c:1](F):[c:2]",
    ),
    (
        "Carboxyl_Methyl_Ester_Prodrug",
        "카복실기 → 메틸 에스터 프로드러그 (장벽 수동확산 증대 · TPSA 감소)",
        "[CX3:1](=O)[OX2H1]>>[CX3:1](=O)OC",
    ),
    (
        "Carboxyl_N_Methylamide",
        "카복실기 → N-메틸아마이드 생체등가체 (대사 안정성 및 TPSA 개선)",
        "[CX3:1](=O)[OX2H1]>>[CX3:1](=O)NC",
    ),
    (
        "Carboxyl_Cyclopropylamide",
        "카복실기 → 사이클로프로필아마이드 (경구 반감기 및 소수성 포켓 정합 개선)",
        "[CX3:1](=O)[OX2H1]>>[CX3:1](=O)NC1CC1",
    ),
    (
        "Aldehyde_Amide_Detox",
        "반응성 알데하이드 → N-메틸아마이드 치환 (Brenk 반응성 독성 경고 해소)",
        "[c,C:1][CX3H1]=O>>[c,C:1]C(=O)NC",
    ),
    (
        "Alcohol_Fluoroethyl_Cap",
        "지방족 -OH → 메톡시 캡핑 (극성 표면적 TPSA 절감)",
        "[CX4:1][OX2H1]>>[CX4:1]OC",
    ),
    (
        "Glycoside_Aglycone_Release",
        "배당체 당 사슬 절단 → 고흡수 아글리콘 코어 추출 (SMIRKS 탈당 유도화)",
        "[O:1][CH1]1O[CH1]([CH2,C])[CH1](O)[CH1](O)[CH1]1O>>[OH1:1]",
    ),
    (
        "Injectable_Hydroxyethylamide_Solubilizer",
        "주사제 가용화 아마이드 치환 (주사용수 LogS 수용해도 향상 · 침전 방지)",
        "[CX3:1](=O)[OX2H1]>>[CX3:1](=O)NCCO",
    ),
    (
        "Phenolic_Methoxyethyl_Injectable_Shield",
        "페놀성 -OH 메톡시에틸 캡핑 (비만세포 MRGPRX2 자극 완화 및 주사 수용해도 균형)",
        "[c:1][OX2H1]>>[c:1]OCCOC",
    ),
]


def mol_to_clean_svg(smiles: str, width: int = 230, height: int = 148) -> str:
    """Renders a crisp, responsive vector SVG chemical depiction using RDKit MolDraw2DSVG."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return ""
    try:
        rdMolDraw2D.PrepareMolForDrawing(mol)
        drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
        opts = drawer.drawOptions()
        opts.clearBackground = True
        opts.bondLineWidth = 1.6
        opts.padding = 0.08
        drawer.DrawMolecule(mol)
        drawer.FinishDrawing()
        svg = drawer.GetDrawingText()
        svg = re.sub(r"<\?xml[^>]*\?>", "", svg).strip()
        svg = re.sub(
            r"<svg\b([^>]*)>",
            f'<svg\\1 style="width:100%;max-width:{width}px;height:auto;display:block;margin:0 auto;">',
            svg,
            count=1,
        )
        return svg
    except Exception:
        return ""


def evaluate_np_candidate(
    smiles: str,
    parent_mol: Chem.Mol,
    parent_fp: Any,
    parent_metrics: Dict[str, float],
    rationale_ko: str,
    source_engine: str,
    objective: str = "oral_bioavailability_qed",
) -> Optional[Dict[str, Any]]:
    """Computes full RDKit drug-likeness, BBB-MPO, PAINS/Brenk audit, and objective rank score."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    try:
        Chem.SanitizeMol(mol)
    except Exception:
        return None

    can_smi = Chem.MolToSmiles(mol)
    mw = float(Descriptors.MolWt(mol))
    if mw < 110 or mw > 780:
        return None

    tpsa = float(rdMolDescriptors.CalcTPSA(mol))
    wlogp = float(Crippen.MolLogP(mol))
    qed_val = float(QED.qed(mol))
    hbd = int(Lipinski.NumHDonors(mol))
    hba = int(Lipinski.NumHAcceptors(mol))

    fp = _MORGAN_GEN.GetFingerprint(mol)
    sim = float(DataStructs.TanimotoSimilarity(parent_fp, fp))

    pains_match = _PAINS_CATALOG.GetFirstMatch(mol)
    brenk_match = _BRENK_CATALOG.GetFirstMatch(mol)
    pains_clean = pains_match is None
    brenk_clean = brenk_match is None

    bbb_mpo = max(
        0.0,
        min(
            1.0,
            0.35 * (1.0 if mw <= 400 else max(0.0, 1.0 - (mw - 400) / 220))
            + 0.40 * (1.0 if tpsa <= 90 else max(0.0, 1.0 - (tpsa - 90) / 75))
            + 0.25 * (1.0 if 0.5 <= wlogp <= 4.2 else 0.45),
        ),
    )
    lipinski_violations = sum([mw > 500, wlogp > 5.0, hbd > 5, hba > 10])
    oral_pass = (lipinski_violations <= 1) and (tpsa <= 131.6)

    if objective == "bbb_cns_penetration":
        composite = 0.48 * bbb_mpo + 0.28 * qed_val + 0.14 * sim + (0.10 if pains_clean else 0.0)
    elif objective == "potency_lipophilicity":
        logp_pref = 1.0 - min(1.0, abs(wlogp - 3.1) / 3.5)
        composite = 0.36 * qed_val + 0.30 * logp_pref + 0.22 * sim + (0.12 if pains_clean else 0.0)
    elif objective == "parenteral_solubility_safety":
        # Aqueous injectable solubility preference (moderate WLOGP -0.5..2.2, TPSA 55..135, zero PAINS/Brenk, low MRGPRX2 cationic-lipophilic liability)
        wfi_sol_pref = 1.0 - min(1.0, abs(wlogp - 1.15) / 3.2)
        has_basic_cation = any(a.GetAtomicNum() == 7 and not a.GetIsAromatic() for a in mol.GetAtoms())
        mrgprx2_clean_bonus = 0.14 if not (has_basic_cation and wlogp >= 2.0) else 0.0
        clean_safety = (0.10 if pains_clean else -0.08) + (0.08 if brenk_clean else -0.05)
        composite = 0.38 * wfi_sol_pref + 0.26 * qed_val + 0.18 * sim + mrgprx2_clean_bonus + clean_safety
    else:
        # Default: oral_bioavailability_qed
        oral_bonus = 0.16 if oral_pass else 0.0
        composite = 0.46 * qed_val + 0.22 * bbb_mpo + 0.16 * sim + oral_bonus - (0.10 if not pains_clean else 0.0)

    # 2026.04 NaFM Scaffold/SideChain + 2026.09 Nature Potency-vs-PK Decoupling Audit (10.1038/s41586-026-11013-5)
    nafm_scaf_ret = round(sim, 3)
    nafm_side_mod = round(1.0 - sim, 3)
    ood_err = 0.35
    try:
        from nature_radar_2026_engine import evaluate_molecule_nature2026_profile

        n26 = evaluate_molecule_nature2026_profile(smiles=can_smi, parent_smiles=parent_metrics.get("smiles"))
        nafm_scaf_ret = n26.get("parent_scaffold_retention", nafm_scaf_ret)
        nafm_side_mod = n26.get("parent_sidechain_modification", nafm_side_mod)
        ood_err = n26.get("ood_reconstruction_error", ood_err)
    except Exception:
        pass

    delta_qed = round(qed_val - parent_metrics["qed"], 3)
    delta_tpsa = round(tpsa - parent_metrics["tpsa"], 2)
    potency_proxy_gain = (2.0 <= wlogp <= 4.2) and (nafm_scaf_ret >= 0.55)
    pk_improved = (delta_qed >= 0.0) and pains_clean and brenk_clean and (oral_pass or objective == "parenteral_solubility_safety")
    if potency_proxy_gain and pk_improved:
        decoupling_verdict = "Pareto_CoOptimized (효력·PK 동반 개선 · 2026.09 Nature 함정 회피)"
    elif potency_proxy_gain and not pk_improved:
        decoupling_verdict = "Potency_Up_PK_Penalty_Trap (효력 치중 · PK 악화 경고 — 2026.09 Nature)"
    elif pk_improved:
        decoupling_verdict = "PK_Exposure_Improved (노출·안전성 우위 개선)"
    else:
        decoupling_verdict = "Exploratory_Analog (탐색적 유사체)"

    return {
        "smiles": can_smi,
        "inchikey14": Chem.MolToInchiKey(mol)[:14],
        "source_engine": source_engine,
        "rationale_ko": rationale_ko,
        "tanimoto_to_parent": round(sim, 3),
        "nafm_scaffold_retention": nafm_scaf_ret,
        "nafm_sidechain_modification": nafm_side_mod,
        "ood_reconstruction_error": ood_err,
        "potency_pk_decoupling_verdict": decoupling_verdict,
        "mw": round(mw, 2),
        "tpsa": round(tpsa, 2),
        "delta_tpsa": delta_tpsa,
        "wlogp": round(wlogp, 2),
        "qed": round(qed_val, 3),
        "delta_qed": delta_qed,
        "hbd": hbd,
        "hba": hba,
        "bbb_mpo_score": round(bbb_mpo, 3),
        "delta_bbb_mpo": round(bbb_mpo - parent_metrics["bbb_mpo_score"], 3),
        "oral_gate_pass": oral_pass,
        "pains_clean": pains_clean,
        "brenk_clean": brenk_clean,
        "alert_note": (
            "무경고 (Clean)"
            if (pains_clean and brenk_clean)
            else (f"PAINS: {pains_match.GetDescription()}" if not pains_clean else f"Brenk: {brenk_match.GetDescription()}")
        ),
        "composite_score": round(composite, 4),
        "svg_2d": mol_to_clean_svg(can_smi),
    }


def _parse_molmim_smiles(result: Dict[str, Any]) -> List[str]:
    """Parses both hosted JSON-string `molecules` and local `generated` lists per molmim-nim SKILL.md."""
    values: List[str] = []
    if isinstance(result.get("generated"), list):
        for item in result["generated"]:
            if isinstance(item, str):
                values.append(item)
            elif isinstance(item, list):
                values.extend(x for x in item if isinstance(x, str))
    molecules = result.get("molecules")
    if isinstance(molecules, str):
        try:
            molecules = json.loads(molecules)
        except Exception:
            molecules = []
    if isinstance(molecules, list):
        for item in molecules:
            if isinstance(item, dict):
                s = item.get("sample") or item.get("smiles")
                if isinstance(s, str):
                    values.append(s)
            elif isinstance(item, str):
                values.append(item)
    return values


def _generate_rdkit_np_bioisosteres(seed_mol: Chem.Mol) -> List[Tuple[str, str]]:
    """Applies 1-step and 2-step curated Natural Product SMIRKS transformations."""
    seen = {Chem.MolToSmiles(seed_mol)}
    candidates: List[Tuple[str, str]] = []

    compiled = [(code, desc, AllChem.ReactionFromSmarts(smirks)) for code, desc, smirks in NP_BIOISOSTERE_REACTIONS]

    # Step 1 transforms
    step1_mols: List[Tuple[Chem.Mol, str]] = []
    for code, desc, rxn in compiled:
        if rxn is None:
            continue
        try:
            prods = rxn.RunReactants((seed_mol,))
        except Exception:
            continue
        for pset in prods[:6]:
            if not pset:
                continue
            pm = pset[0]
            try:
                Chem.SanitizeMol(pm)
                smi = Chem.MolToSmiles(pm)
            except Exception:
                continue
            if smi not in seen:
                seen.add(smi)
                candidates.append((smi, desc))
                step1_mols.append((pm, desc))

    # Step 2 synergistic medicinal chemistry combinations (e.g. Deglycosylation + Fluorination / Methylation)
    for base_m, base_desc in step1_mols[:6]:
        for code, desc, rxn in compiled[:6]:
            if rxn is None:
                continue
            try:
                prods = rxn.RunReactants((base_m,))
            except Exception:
                continue
            for pset in prods[:2]:
                if not pset:
                    continue
                pm = pset[0]
                try:
                    Chem.SanitizeMol(pm)
                    smi = Chem.MolToSmiles(pm)
                except Exception:
                    continue
                if smi not in seen:
                    seen.add(smi)
                    short_combo = f"복합 유도화: {base_desc.split('(')[0].strip()} + {desc.split('(')[0].strip()}"
                    candidates.append((smi, short_combo))
                    if len(candidates) >= 24:
                        return candidates
    return candidates


def run_stage11_derivative_optimization(
    seed_smiles: str,
    seed_name: str = "Herbal_Lead",
    objective: str = "oral_bioavailability_qed",
    target_symbol: Optional[str] = None,
    num_candidates: int = 8,
    min_similarity: float = 0.42,
    force_refresh: bool = False,
) -> Dict[str, Any]:
    """
    Runs Stage 11 Natural Product Derivative Optimization:
      - Uses live NVIDIA MolMIM / GenMol NIM when NGC_API_KEY / NVIDIA_API_KEY is available.
      - Uses RDKit SMIRKS Medicinal Chemistry Bioisostere Engine when offline / no API key.
      - Optionally scores the #1 derivative in 3D against `target_symbol` via Stage 2 bridge.
    """
    parent_mol = Chem.MolFromSmiles(seed_smiles)
    if parent_mol is None:
        raise ValueError(f"Invalid seed SMILES: {seed_smiles}")
    Chem.SanitizeMol(parent_mol)
    can_parent = Chem.MolToSmiles(parent_mol)
    parent_ik14 = Chem.MolToInchiKey(parent_mol)[:14]
    parent_fp = _MORGAN_GEN.GetFingerprint(parent_mol)

    p_mw = float(Descriptors.MolWt(parent_mol))
    p_tpsa = float(rdMolDescriptors.CalcTPSA(parent_mol))
    p_logp = float(Crippen.MolLogP(parent_mol))
    p_qed = float(QED.qed(parent_mol))
    p_bbb = max(
        0.0,
        min(
            1.0,
            0.35 * (1.0 if p_mw <= 400 else max(0.0, 1.0 - (p_mw - 400) / 220))
            + 0.40 * (1.0 if p_tpsa <= 90 else max(0.0, 1.0 - (p_tpsa - 90) / 75))
            + 0.25 * (1.0 if 0.5 <= p_logp <= 4.2 else 0.45),
        ),
    )
    parent_metrics = {
        "name": seed_name,
        "smiles": can_parent,
        "inchikey14": parent_ik14,
        "mw": round(p_mw, 2),
        "tpsa": round(p_tpsa, 2),
        "wlogp": round(p_logp, 2),
        "qed": round(p_qed, 3),
        "bbb_mpo_score": round(p_bbb, 3),
        "oral_gate_pass": (p_mw <= 500 and p_tpsa <= 131.6),
        "pains_clean": _PAINS_CATALOG.GetFirstMatch(parent_mol) is None,
        "svg_2d": mol_to_clean_svg(can_parent),
    }

    status = get_bionemo_runtime_status()
    api_key = resolve_bionemo_api_key()
    mode = status["nim_api_mode"]
    can_call_nim = bool(api_key) or (mode == "local")
    tier_tag = f"{mode}_molmim_genmol_nim" if can_call_nim else "local_rdkit_bioisostere_cpu"

    cache_key = hashlib.sha256(
        f"stage11|{tier_tag}|{parent_ik14}|{objective}|{min_similarity:.2f}|{target_symbol or ''}".encode("utf-8")
    ).hexdigest()
    if not force_refresh:
        cached = _cache_get(cache_key)
        if cached is not None:
            return cached

    raw_candidates: List[Tuple[str, str, str]] = []
    nim_note: Optional[str] = None
    is_live_nim = False

    if can_call_nim:
        # 1) Official MolMIM NIM CMA-ES latent-space property optimization
        molmim_url = (
            "https://health.api.nvidia.com/v1/biology/nvidia/molmim/generate"
            if mode == "hosted"
            else f"{os.getenv('MOLMIM_NIM_URL', 'http://localhost:8000').rstrip('/')}/generate"
        )
        headers = {"Content-Type": "application/json"}
        if mode == "hosted" and api_key:
            headers["Authorization"] = f"Bearer {api_key}"

        prop_name = "plogP" if objective == "potency_lipophilicity" else "QED"
        payload = {
            "smi": can_parent,
            "algorithm": "CMA-ES",
            "num_molecules": max(12, num_candidates * 2),
            "property_name": prop_name,
            "minimize": False,
            "min_similarity": max(0.25, min(0.7, float(min_similarity))),
            "particles": 10,
            "iterations": 5,
        }
        try:
            resp = requests.post(molmim_url, headers=headers, json=payload, timeout=150)
            resp.raise_for_status()
            smis = _parse_molmim_smiles(resp.json())
            for s in smis:
                if s and s != can_parent:
                    raw_candidates.append((s, f"MolMIM NIM CMA-ES 잠재공간 최적화 ({prop_name} 목표)", "MolMIM-NIM"))
            if raw_candidates:
                is_live_nim = True
        except Exception as exc:
            nim_note = f"MolMIM NIM 호출 실패 → 로컬 RDKit 생체등가체 엔진으로 자동 보완 ({type(exc).__name__})"

        # 2) Optional GenMol NIM SAFE motif extension if safe-mol is installed
        try:
            import safe as sf  # type: ignore

            genmol_url = (
                "https://health.api.nvidia.com/v1/biology/nvidia/genmol/generate"
                if mode == "hosted"
                else f"{os.getenv('GENMOL_NIM_URL', 'http://localhost:8000').rstrip('/')}/generate"
            )
            safe_str = sf.encode(can_parent) + ".[*{3-7}]"
            gresp = requests.post(
                genmol_url,
                headers=headers,
                json={
                    "smiles": safe_str,
                    "num_molecules": 12,
                    "scoring": "QED",
                    "unique": True,
                    "temperature": "1.0",
                    "noise": "1.0",
                },
                timeout=150,
            )
            gresp.raise_for_status()
            for m in gresp.json().get("molecules", []):
                gs = m.get("smiles") if isinstance(m, dict) else None
                if gs and gs != can_parent:
                    raw_candidates.append((gs, "GenMol NIM SAFE 스캐폴드 장식 최적화", "GenMol-NIM"))
                    is_live_nim = True
        except Exception:
            pass

    # Always supplement or fall back to curated RDKit NP Bioisostere SMIRKS so rich medicinal chemistry analogs appear
    if not raw_candidates:
        for smi, desc in _generate_rdkit_np_bioisosteres(parent_mol):
            raw_candidates.append((smi, desc, "RDKit-NP-Bioisostere"))

    seen_ik = {parent_ik14}
    scored: List[Dict[str, Any]] = []
    for smi, rationale, src in raw_candidates:
        ev = evaluate_np_candidate(
            smiles=smi,
            parent_mol=parent_mol,
            parent_fp=parent_fp,
            parent_metrics=parent_metrics,
            rationale_ko=rationale,
            source_engine=src,
            objective=objective,
        )
        if ev is None or ev["inchikey14"] in seen_ik:
            continue
        seen_ik.add(ev["inchikey14"])
        scored.append(ev)

    scored.sort(key=lambda x: x["composite_score"], reverse=True)
    top_list = scored[: max(1, int(num_candidates))]

    # Optional automatic 3D docking/co-folding of the #1 ranked derivative against target_symbol
    lead_3d_preview: Optional[Dict[str, Any]] = None
    if top_list and target_symbol:
        try:
            c3d = predict_target_ligand_3d_complex(
                target_symbol=target_symbol,
                ligand_smiles=top_list[0]["smiles"],
                compound_name=f"{seed_name}_Deriv1",
            )
            lead_3d_preview = {
                "target_symbol": c3d["target_symbol"],
                "execution_mode": c3d["execution_mode"],
                "affinity": c3d["affinity"],
                "contact_count": len(c3d["scene_3d"]["contacts"]),
            }
        except Exception:
            lead_3d_preview = None

    result_obj = {
        "ok": True,
        "execution_mode": f"live_{mode}_molmim_nim" if is_live_nim else "local_rdkit_bioisostere_cpu",
        "execution_badge": (
            "LIVE NVIDIA BioNeMo MolMIM/GenMol NIM (CMA-ES 잠재공간 유도화)"
            if is_live_nim
            else "로컬 RDKit 천연물 의약화학 생체등가체(Bioisostere) 엔진 (NVIDIA_API_KEY 입력 시 MolMIM NIM 전환)"
        ),
        "is_live_nim": is_live_nim,
        "nim_note": nim_note,
        "cache_hit": False,
        "objective": objective,
        "parent": parent_metrics,
        "candidates": top_list,
        "top_derivative_3d": lead_3d_preview,
    }
    if is_live_nim:
        _cache_put(cache_key, "stage11-molmim", target_symbol or "NP", parent_ik14, result_obj["execution_mode"], result_obj)
    return result_obj


if __name__ == "__main__":
    # Smoke test with Baicalin (high-TPSA poorly absorbed flavone glucuronide)
    baicalin_smi = "O=C(O)C1OC(Oc2cc3oc(-c4ccccc4)cc(=O)c3c(O)c2O)C(O)C(O)C1O"
    out = run_stage11_derivative_optimization(
        seed_smiles=baicalin_smi,
        seed_name="Baicalin (황금 배당체)",
        objective="oral_bioavailability_qed",
        target_symbol="RELA",
    )
    print(
        f"[Stage 11 Smoke] mode={out['execution_mode']} | parent TPSA={out['parent']['tpsa']} QED={out['parent']['qed']} | "
        f"generated={len(out['candidates'])}"
    )
    if out["candidates"]:
        top = out["candidates"][0]
        print(
            f"  #1 Derivative: {top['rationale_ko']} | TPSA={top['tpsa']} ({top['delta_tpsa']:+.1f}) | "
            f"QED={top['qed']} ({top['delta_qed']:+.3f}) | PAINS_clean={top['pains_clean']}"
        )
