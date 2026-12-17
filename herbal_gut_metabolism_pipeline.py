"""
Stage 1: Herbal Medicine Glycoside Screening, Gut Microbial Biotransformation
(BioTransformer 3.0 JAR + Built-in RDKit SMIRKS Gut Enzymatic Fallback),
Lineage-Preserving InChIKey Deduplication, and Modern ADME / Tiering Pipeline.
"""

from __future__ import annotations

import argparse
import json
import logging
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Descriptors, FilterCatalog, QED, rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger("stage1_gut_metabolism")


@dataclass
class PipelineConfig:
    bt_jar_path: Path = Path("./external/biotransformer/biotransformer-3.0.0.jar")
    java_bin: str = "java"
    java_heap_mem: str = "-Xmx4g"
    bt_type: str = "hgut"
    n_steps: int = 2
    bt_sequence: Optional[str] = None
    run_on_o_glycosides: bool = True
    run_on_c_glycosides: bool = False
    run_on_all_low_adme: bool = True
    collapse_stereoisomers: bool = False
    canonicalize_tautomers: bool = True
    max_workers: int = 4
    timeout_sec: int = 120
    min_metabolite_mw: float = 100.0
    administration_route: str = "oral"


_LARGEST_FRAG = rdMolStandardize.LargestFragmentChooser()
_UNCHARGER = rdMolStandardize.Uncharger()
_TAUTOMER_ENUM = rdMolStandardize.TautomerEnumerator()
_TAUTOMER_ENUM.SetRemoveSp3Stereo(False)
_TAUTOMER_ENUM.SetRemoveBondStereo(False)

_ALLOWED_ATOMIC_NUMS = {1, 6, 7, 8, 9, 15, 16, 17, 35, 53}

_SMARTS_O_GLYCOSIDE = [
    Chem.MolFromSmarts("[C;R]1([OX2;!R][#6])[C;R]([OX2])[C;R]([OX2])[C;R]([OX2])[C;R][O;R]1"),
    Chem.MolFromSmarts("[C;R]1([OX2;!R][#6])[C;R]([OX2])[C;R]([OX2])[C;R][O;R]1"),
]
_SMARTS_C_GLYCOSIDE = [
    Chem.MolFromSmarts("[C;R]1([c])[C;R]([OX2])[C;R]([OX2])[C;R]([OX2])[C;R][O;R]1"),
    Chem.MolFromSmarts("[C;R]1([c])[C;R]([OX2])[C;R]([OX2])[C;R][O;R]1"),
]

_PAINS_PARAMS = FilterCatalog.FilterCatalogParams()
_PAINS_PARAMS.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
_PAINS_CATALOG = FilterCatalog.FilterCatalog(_PAINS_PARAMS)

# Built-in RDKit Gut Microbial Enzymatic Reaction Rules (Fallback when Java / BioTransformer JAR is unavailable)
_GUT_ENZYME_SMIRKS: List[Tuple[str, str, Any]] = [
    (
        "Gut_Beta_Glucosidase_Glucuronidase_Pyranose",
        "Microbial beta-glucosidase / beta-glucuronidase O-pyranoside hydrolysis",
        AllChem.ReactionFromSmarts(
            "[#6;!R,c:1][OX2;!R:2][C;R:3]1[O;R:4][C;R:5][C;R:6]([OX2])[C;R:7]([OX2])[C;R:8]1([OX2])>>[#6:1][OH:2].[OH][C:3]1[O:4][C:5][C:6]([OX2])[C:7]([OX2])[C:8]1([OX2])"
        ),
    ),
    (
        "Gut_Alpha_Rhamnosidase_Furanose",
        "Microbial alpha-rhamnosidase / furanosidase O-glycosidic cleavage",
        AllChem.ReactionFromSmarts(
            "[#6;!R,c:1][OX2;!R:2][C;R:3]1[O;R:4][C;R:5][C;R:6]([OX2])[C;R:7]1([OX2])>>[#6:1][OH:2].[OH][C:3]1[O:4][C:5][C:6]([OX2])[C:7]1([OX2])"
        ),
    ),
    (
        "Gut_Phenolic_Esterase",
        "Microbial cinnamoyl / phenolic esterase hydrolysis (e.g., chlorogenic acid -> caffeic acid)",
        AllChem.ReactionFromSmarts(
            "[#6:1][C:2](=[O:3])[OX2:4][#6;R:5]>>[#6:1][C:2](=[O:3])[OH].[OH:4][#6:5]"
        ),
    ),
    (
        "Gut_Bacterial_Nitroreductase_Iminium",
        "Bacterial nitroreductase isoquinoline iminium reduction (e.g., berberine -> dihydroberberine)",
        AllChem.ReactionFromSmarts(
            "[c:1]1[c:2][n+:3]2[c:4]([c:5][c:6]1)[C:7][C:8][c:9]2>>[c:1]1[c:2][N:3]2[C:4]([c:5][c:6]1)[C:7][C:8][c:9]2"
        ),
    ),
]

# Known canonical aglycone names for clean human-readable metabolite labeling
_KNOWN_METABOLITE_NAMES: Dict[str, str] = {}


def _init_known_metabolite_lookup() -> None:
    if _KNOWN_METABOLITE_NAMES:
        return
    known = [
        ("Baicalein", "O=c1cc(-c2ccccc2)oc2cc(O)c(O)c(O)c12"),
        ("Wogonin", "COc1c(O)cc(O)c2c(=O)cc(-c3ccccc3)oc12"),
        ("Quercetin", "O=c1c(O)c(-c2ccc(O)c(O)c2)oc2cc(O)cc(O)c12"),
        ("Caffeic_acid", "O=C(O)/C=C/c1ccc(O)c(O)c1"),
        ("Quinic_acid", "O=C(O)C1(O)CC(O)C(O)C(O)C1"),
        ("Dihydroberberine", "COc1ccc2c(c1OC)CN1CCc3cc4c(cc3C1C2)OCO4"),
        ("Protopanaxatriol", "CC(C)=CCC[C@](C)(O)[C@H]1CC[C@]2(C)[C@@H]1[C@H](O)C[C@@H]1[C@@]3(C)CC[C@H](O)[C@@](C)(C)[C@@H]3[C@@H](O)C[C@]12C"),
        ("Chrysophanol", "Cc1cc(O)c2c(=O)c3cccc(O)c3c(=O)c2c1"),
        ("Emodin", "Cc1cc(O)c2c(=O)c3c(O)cc(O)cc3c(=O)c2c1"),
        ("Rhein", "O=C(O)c1cc(O)c2c(=O)c3cccc(O)c3c(=O)c2c1"),
        ("Liquiritigenin", "O=C1CC(c2ccc(O)cc2)Oc2cc(O)ccc12"),
        ("Genipin", "COC(=O)C1=CO[C@@H](O)[C@H]2C(=CCC12)CO"),
        ("Calycosin", "COc1ccc(-c2coc3cc(O)ccc3c2=O)cc1O"),
        ("Daidzein", "O=c1c(-c2ccc(O)cc2)coc2cc(O)ccc12"),
        ("Hesperetin", "COc1ccc([C@@H]2CC(=O)c3c(O)cc(O)cc3O2)cc1O"),
        ("Luteolin", "O=c1cc(-c2ccc(O)c(O)c2)oc2cc(O)cc(O)c12"),
    ]
    for name, smi in known:
        st = standardize_smiles(smi)
        if st:
            _KNOWN_METABOLITE_NAMES[str(st["inchikey_14"])] = name


def standardize_smiles(smiles: str, canonicalize_tautomer: bool = True) -> Optional[Dict[str, object]]:
    if not isinstance(smiles, str) or not smiles.strip():
        return None
    mol = Chem.MolFromSmiles(smiles.strip())
    if mol is None:
        return None
    try:
        mol = _LARGEST_FRAG.choose(mol)
        mol = _UNCHARGER.uncharge(mol)
        if canonicalize_tautomer:
            mol = _TAUTOMER_ENUM.Canonicalize(mol)
        Chem.SanitizeMol(mol)
    except Exception:
        return None
    can_smiles = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
    inchikey = Chem.MolToInchiKey(mol)
    if not inchikey:
        return None
    return {
        "mol": mol,
        "std_smiles": can_smiles,
        "inchikey": inchikey,
        "inchikey_14": inchikey[:14],
    }


def is_bt_eligible(mol: Chem.Mol) -> bool:
    mw = Descriptors.MolWt(mol)
    if mw >= 1500.0 or mw < 50.0:
        return False
    atomic_nums = {atom.GetAtomicNum() for atom in mol.GetAtoms()}
    if 6 not in atomic_nums:
        return False
    return atomic_nums.issubset(_ALLOWED_ATOMIC_NUMS)


def is_pure_carbohydrate(mol: Chem.Mol) -> bool:
    if rdMolDescriptors.CalcNumAromaticRings(mol) > 0:
        return False
    atom_counts: Dict[int, int] = {}
    for atom in mol.GetAtoms():
        z = atom.GetAtomicNum()
        atom_counts[z] = atom_counts.get(z, 0) + 1
    n_c = atom_counts.get(6, 0)
    n_o = atom_counts.get(8, 0)
    if n_c == 0 or atom_counts.get(7, 0) > 0 or atom_counts.get(16, 0) > 0:
        return False
    return (n_o / n_c) >= 0.80


def classify_glycoside(mol: Chem.Mol) -> str:
    if is_pure_carbohydrate(mol):
        return "Pure_Carbohydrate"
    has_o_gly = any(mol.HasSubstructMatch(p) for p in _SMARTS_O_GLYCOSIDE if p)
    has_c_gly = any(mol.HasSubstructMatch(p) for p in _SMARTS_C_GLYCOSIDE if p)
    if has_o_gly and has_c_gly:
        return "O_and_C_Glycoside"
    if has_o_gly:
        return "O_Glycoside"
    if has_c_gly:
        return "C_Glycoside"
    return "Non_Glycoside"


def calc_adme_properties(mol: Chem.Mol) -> Dict[str, object]:
    mw = round(Descriptors.MolWt(mol), 2)
    wlogp = round(Descriptors.MolLogP(mol), 2)
    tpsa = round(rdMolDescriptors.CalcTPSA(mol), 2)
    hbd = int(rdMolDescriptors.CalcNumHBD(mol))
    hba = int(rdMolDescriptors.CalcNumHBA(mol))
    rotb = int(rdMolDescriptors.CalcNumRotatableBonds(mol))
    fsp3 = round(rdMolDescriptors.CalcFractionCSP3(mol), 3)
    qed_score = round(QED.qed(mol), 3)
    has_pains = bool(_PAINS_CATALOG.HasMatch(mol))
    lipinski_viol = int(mw > 500) + int(wlogp > 5) + int(hbd > 5) + int(hba > 10)
    egan_pass = (tpsa <= 131.6) and (-2.3 <= wlogp <= 5.88)
    veber_pass = (tpsa <= 140.0) and (rotb <= 10)
    adme_pass = (egan_pass or veber_pass) and (mw <= 750.0) and (lipinski_viol <= 2)
    return {
        "MW": mw, "WLOGP": wlogp, "TPSA": tpsa, "HBD": hbd, "HBA": hba,
        "RotBonds": rotb, "Fsp3": fsp3, "QED": qed_score,
        "Lipinski_Violations": lipinski_viol, "Egan_Pass": egan_pass,
        "Veber_Pass": veber_pass, "ADME_Pass": adme_pass, "PAINS_Alert": has_pains,
    }


def assign_tier(row: pd.Series, min_mw: float) -> Tuple[str, str]:
    if row["MW"] < min_mw:
        return "Excluded", "Too small fragment"
    if row["source_type"] == "gut_metabolite" and row["is_pure_sugar"]:
        return "Excluded", "Cleaved free sugar byproduct"
    if row["is_blood_absorbed"]:
        return "Tier1_Empirical_Blood", "TrackA_Systemic_Targets"
    if row["is_marker"] and row["ADME_Pass"]:
        return "Tier1_Marker_Bioavailable", "TrackC_Systemic_Targets"
    if "gut_metabolite" in row["source_type"] and row["ADME_Pass"]:
        return "Tier2_Gut_Metabolite_Active", "TrackB_Systemic_Targets"
    if "parent" in row["source_type"] and row["ADME_Pass"]:
        return "Tier2_Parent_Bioavailable", "TrackC_Systemic_Targets"
    if row["is_pure_sugar"] or row["is_marker"] or row["glycoside_class"] != "Non_Glycoside" or not row["ADME_Pass"]:
        return "Tier3_Unabsorbed_Gut_Axis", "TrackD_Local_or_MASI_gutMGene"
    return "Excluded", "Failed ADME"


def assign_tier_parenteral(row: pd.Series, min_mw: float) -> Tuple[str, str]:
    """Tier assignment for parenteral/injectable administration (bypasses intestinal TPSA barrier & gut flora)."""
    if row["MW"] < min_mw:
        return "Excluded", "Too small fragment"
    f_stat = str(row.get("filter_status", "Retained_Sterile_Injectable"))
    if row["is_pure_sugar"] or f_stat != "Retained_Sterile_Injectable" or float(row.get("effective_mg_g", 0.0)) < 0.025:
        return "Excluded_Extraction_Filtered", f_stat
    if "plasma_metabolite" in str(row["source_type"]) and "parent" not in str(row["source_type"]):
        return "Tier2_Plasma_Esterase_Metabolite", "TrackB_Parenteral_Plasma_CES"
    return "Tier1_Parenteral_Direct_Systemic", "TrackA_Parenteral_Intravascular"


def _should_biotransform(gly_class: str, adme_pass: bool, is_blood: bool, cfg: PipelineConfig) -> bool:
    if gly_class == "Pure_Carbohydrate":
        return False
    if cfg.run_on_o_glycosides and gly_class in ("O_Glycoside", "O_and_C_Glycoside"):
        return True
    if cfg.run_on_c_glycosides and gly_class in ("C_Glycoside", "O_and_C_Glycoside"):
        return True
    if cfg.run_on_all_low_adme and (not adme_pass or not is_blood):
        return True
    return False


def _run_external_biotransformer(smiles: str, parent_name: str, cfg: PipelineConfig) -> List[Dict[str, str]]:
    with tempfile.TemporaryDirectory() as tmp:
        out_csv = Path(tmp) / "bt_out.csv"
        cmd = [
            cfg.java_bin,
            cfg.java_heap_mem,
            "-jar",
            str(cfg.bt_jar_path),
            "-k", "pred",
            "-b", cfg.bt_type,
            "-ismi", smiles,
            "-ocsv", str(out_csv),
            "-s", str(cfg.n_steps),
        ]
        subprocess.run(cmd, check=True, timeout=cfg.timeout_sec, capture_output=True, text=True)
        if not out_csv.is_file():
            return []
        df = pd.read_csv(out_csv)
        results: List[Dict[str, str]] = []
        smi_col = next((c for c in df.columns if "SMILES" in c.upper()), None)
        rxn_col = next((c for c in df.columns if "REACTION" in c.upper()), None)
        if not smi_col:
            return []
        for idx, r in df.iterrows():
            s = str(r.get(smi_col, "")).strip()
            if s:
                results.append({
                    "smiles": s,
                    "reaction": str(r.get(rxn_col, "BioTransformer_hgut")),
                    "parent_name": parent_name,
                    "engine": "BioTransformer3_JAR",
                })
        return results


def _run_rdkit_smirks_gut_biotransform(
    raw_smiles: str,
    std_mol: Chem.Mol,
    parent_name: str,
    cfg: PipelineConfig,
) -> List[Dict[str, str]]:
    """Multi-step RDKit Reaction SMARTS human gut microbial enzymatic biotransformation engine."""
    _init_known_metabolite_lookup()
    # Keep raw_smiles mol too so charged quaternary alkaloids like Berberine ([n+]) match iminium reduction before uncharging
    raw_mol = Chem.MolFromSmiles(raw_smiles)
    frontier: List[Chem.Mol] = [m for m in [raw_mol, std_mol] if m is not None]
    seen_ik: set[str] = set()
    parent_st = standardize_smiles(raw_smiles, cfg.canonicalize_tautomers)
    if parent_st:
        seen_ik.add(str(parent_st["inchikey"]))

    metabolites: List[Dict[str, str]] = []
    for step in range(1, cfg.n_steps + 1):
        next_frontier: List[Chem.Mol] = []
        for mol in frontier:
            for rule_id, _, rxn in _GUT_ENZYME_SMIRKS:
                if rxn is None:
                    continue
                try:
                    psets = rxn.RunReactants((mol,))
                except Exception:
                    continue
                for pset in psets:
                    for prod in pset:
                        try:
                            Chem.SanitizeMol(prod)
                            psmi = Chem.MolToSmiles(prod, isomericSmiles=True)
                        except Exception:
                            continue
                        st = standardize_smiles(psmi, cfg.canonicalize_tautomers)
                        if not st:
                            continue
                        ik = str(st["inchikey"])
                        if ik in seen_ik:
                            continue
                        seen_ik.add(ik)
                        p_mol = st["mol"]
                        next_frontier.append(p_mol)
                        metabolites.append({
                            "smiles": str(st["std_smiles"]),
                            "reaction": f"{rule_id}_step{step}",
                            "parent_name": parent_name,
                            "engine": "RDKit_SMIRKS_GutEnzyme",
                        })
        if not next_frontier:
            break
        frontier = next_frontier
    return metabolites


def run_stage1_pipeline(
    input_csv: Path,
    out_dir: Path,
    cfg: Optional[PipelineConfig] = None,
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    cfg = cfg or PipelineConfig()
    _init_known_metabolite_lookup()
    out_dir.mkdir(parents=True, exist_ok=True)

    raw_df = pd.read_csv(input_csv)
    required_cols = {"compound_name", "smiles"}
    if not required_cols.issubset(raw_df.columns):
        raise ValueError(f"Stage 1 input CSV missing required columns {required_cols}: {input_csv}")

    is_injectable = (
        str(cfg.administration_route).strip().lower() in ("injectable", "parenteral")
        or ("administration_route" in raw_df.columns and (raw_df["administration_route"].astype(str) == "injectable").any())
    )
    use_jar = (not is_injectable) and cfg.bt_jar_path.is_file()
    if is_injectable:
        engine_mode = "Parenteral_Direct_Intravascular_and_Plasma_CES_Esterase"
    else:
        engine_mode = "BioTransformer3_JAR" if use_jar else "RDKit_SMIRKS_GutEnzyme_Fallback"
    logger.info("Stage 1 시작 (%d 입력 행) | 경로: %s | 대사 엔진: %s", len(raw_df), "injectable" if is_injectable else "oral", engine_mode)

    raw_candidates: List[Dict[str, Any]] = []
    bt_jobs: List[Tuple[str, Chem.Mol, str, float, str]] = []

    for _, row in raw_df.iterrows():
        cname = str(row["compound_name"]).strip()
        raw_smi = str(row["smiles"]).strip()
        st = standardize_smiles(raw_smi, cfg.canonicalize_tautomers)
        if not st:
            logger.warning("유효하지 않은 SMILES 제외: %s (%s)", cname, raw_smi)
            continue
        mol = st["mol"]
        gly_class = classify_glycoside(mol)
        pure_sugar = gly_class == "Pure_Carbohydrate"
        adme = calc_adme_properties(mol)
        is_blood = bool(row.get("is_blood_absorbed", False))
        is_marker = bool(row.get("is_marker", False))
        abundance = float(row.get("effective_mg_g", row.get("relative_abundance", 1.0)))
        herb_src = str(row.get("herb_source", "Unknown_Herb"))

        extra_parenteral: Dict[str, Any] = {}
        if is_injectable:
            for pcol in (
                "raw_herb_mg_g", "extraction_yield_pct", "vehicle_retention_pct",
                "total_parenteral_yield_pct", "hsp_ra_distance", "steam_volatility_idx", "filter_status",
            ):
                if pcol in row.index:
                    extra_parenteral[pcol] = row[pcol]

        if is_injectable:
            # In parenteral injection, zero gut-microbial deglycosylation/nitroreductase occurs.
            # Only unhindered phenolic esters undergo partial (~18%) human plasma CES1/CES2 esterase hydrolysis.
            ester_rxn = _GUT_ENZYME_SMIRKS[2][2]
            spawned_plasma_ester = False
            f_stat = str(row.get("filter_status", "Retained_Sterile_Injectable"))
            if (not pure_sugar) and f_stat == "Retained_Sterile_Injectable" and abundance >= 0.05 and ester_rxn is not None and gly_class == "Non_Glycoside":
                try:
                    psets = ester_rxn.RunReactants((mol,))
                except Exception:
                    psets = ()
                seen_p_ik = {str(st["inchikey"])}
                for pset in psets:
                    for prod in pset:
                        try:
                            Chem.SanitizeMol(prod)
                            pst = standardize_smiles(Chem.MolToSmiles(prod, isomericSmiles=True), cfg.canonicalize_tautomers)
                        except Exception:
                            pst = None
                        if not pst or str(pst["inchikey"]) in seen_p_ik:
                            continue
                        pmol = pst["mol"]
                        padme = calc_adme_properties(pmol)
                        if float(padme["MW"]) < cfg.min_metabolite_mw or classify_glycoside(pmol) == "Pure_Carbohydrate":
                            continue
                        seen_p_ik.add(str(pst["inchikey"]))
                        pik14 = str(pst["inchikey_14"])
                        p_name = _KNOWN_METABOLITE_NAMES.get(pik14, f"{cname}_PlasmaCES")
                        spawned_plasma_ester = True
                        raw_candidates.append({
                            "compound_name": p_name,
                            "std_smiles": pst["std_smiles"],
                            "inchikey": pst["inchikey"],
                            "inchikey_14": pik14,
                            "source_type": "plasma_metabolite",
                            "parent_compounds": cname,
                            "transformation_rule": "Human_Plasma_CES1_CES2_Esterase",
                            "herb_source": herb_src,
                            "effective_mg_g": round(abundance * 0.18, 4),
                            "is_blood_absorbed": True,
                            "is_marker": False,
                            "glycoside_class": classify_glycoside(pmol),
                            "is_pure_sugar": False,
                            **extra_parenteral,
                            **padme,
                        })
            raw_candidates.append({
                "compound_name": cname,
                "std_smiles": st["std_smiles"],
                "inchikey": st["inchikey"],
                "inchikey_14": st["inchikey_14"],
                "source_type": "parent",
                "parent_compounds": cname,
                "transformation_rule": "Parenteral_Intact_Extracted",
                "herb_source": herb_src,
                "effective_mg_g": round(abundance * (0.82 if spawned_plasma_ester else 1.0), 4),
                "is_blood_absorbed": is_blood,
                "is_marker": is_marker,
                "glycoside_class": gly_class,
                "is_pure_sugar": pure_sugar,
                **extra_parenteral,
                **adme,
            })
        else:
            raw_candidates.append({
                "compound_name": cname,
                "std_smiles": st["std_smiles"],
                "inchikey": st["inchikey"],
                "inchikey_14": st["inchikey_14"],
                "source_type": "parent",
                "parent_compounds": cname,
                "transformation_rule": "Original_Constituent",
                "herb_source": herb_src,
                "effective_mg_g": abundance,
                "is_blood_absorbed": is_blood,
                "is_marker": is_marker,
                "glycoside_class": gly_class,
                "is_pure_sugar": pure_sugar,
                **adme,
            })

            if is_bt_eligible(mol) and _should_biotransform(gly_class, bool(adme["ADME_Pass"]), is_blood, cfg):
                bt_jobs.append((raw_smi, mol, cname, abundance * 0.65, herb_src))

    # Execute gut microbial biotransformation across eligible compounds
    def _exec_one(job: Tuple[str, Chem.Mol, str, float, str]) -> Tuple[Tuple[str, Chem.Mol, str, float, str], List[Dict[str, str]]]:
        r_smi, s_mol, pname, abund, hsrc = job
        if use_jar:
            try:
                return job, _run_external_biotransformer(str(Chem.MolToSmiles(s_mol)), pname, cfg)
            except Exception as exc:
                logger.warning("BioTransformer JAR 호출 실패 (%s), RDKit SMIRKS 폴백 전환: %s", pname, exc)
        return job, _run_rdkit_smirks_gut_biotransform(r_smi, s_mol, pname, cfg)

    with ThreadPoolExecutor(max_workers=max(1, cfg.max_workers)) as pool:
        futures = [pool.submit(_exec_one, jb) for jb in bt_jobs]
        for fut in as_completed(futures):
            (_, _, pname, abund, hsrc), met_list = fut.result()
            for idx, m in enumerate(met_list, start=1):
                st = standardize_smiles(m["smiles"], cfg.canonicalize_tautomers)
                if not st:
                    continue
                mol = st["mol"]
                ik14 = str(st["inchikey_14"])
                met_name = _KNOWN_METABOLITE_NAMES.get(ik14, f"{pname}_GutMet{idx}")
                gly_class = classify_glycoside(mol)
                pure_sugar = gly_class == "Pure_Carbohydrate"
                adme = calc_adme_properties(mol)
                raw_candidates.append({
                    "compound_name": met_name,
                    "std_smiles": st["std_smiles"],
                    "inchikey": st["inchikey"],
                    "inchikey_14": ik14,
                    "source_type": "gut_metabolite",
                    "parent_compounds": pname,
                    "transformation_rule": m["reaction"],
                    "herb_source": hsrc,
                    "effective_mg_g": round(abund, 3),
                    "is_blood_absorbed": False,
                    "is_marker": False,
                    "glycoside_class": gly_class,
                    "is_pure_sugar": pure_sugar,
                    **adme,
                })

    cand_df = pd.DataFrame(raw_candidates)
    dedup_key = "inchikey_14" if cfg.collapse_stereoisomers else "inchikey"

    # Lineage-preserving deduplication (merging parent + gut_metabolite provenance cleanly)
    merged_rows: List[Dict[str, Any]] = []
    for _, grp in cand_df.groupby(dedup_key, sort=False):
        # Prefer parent canonical compound name over generic _GutMet label
        parent_sub = grp[grp["source_type"] == "parent"]
        primary = parent_sub.iloc[0] if not parent_sub.empty else grp.iloc[0]

        src_set = sorted(set(grp["source_type"].tolist()))
        merged_source = "+".join(src_set)  # e.g. "gut_metabolite+parent" or "parent" or "gut_metabolite"
        if merged_source == "gut_metabolite+parent":
            merged_source = "parent+gut_metabolite"

        row_dict = primary.to_dict()
        row_dict["source_type"] = merged_source
        row_dict["parent_compounds"] = ";".join(sorted(set(grp["parent_compounds"].astype(str))))
        row_dict["transformation_rule"] = ";".join(sorted(set(grp["transformation_rule"].astype(str))))
        row_dict["herb_source"] = ";".join(sorted(set(grp["herb_source"].astype(str))))
        row_dict["effective_mg_g"] = round(float(grp["effective_mg_g"].sum()), 3)
        row_dict["is_blood_absorbed"] = bool(grp["is_blood_absorbed"].any())
        row_dict["is_marker"] = bool(grp["is_marker"].any())
        merged_rows.append(row_dict)

    dedup_df = pd.DataFrame(merged_rows)
    tier_fn = assign_tier_parenteral if is_injectable else assign_tier
    tiers_tracks = dedup_df.apply(lambda r: tier_fn(r, cfg.min_metabolite_mw), axis=1)
    dedup_df["compound_tier"] = [t[0] for t in tiers_tracks]
    dedup_df["analysis_track"] = [t[1] for t in tiers_tracks]

    # Dual-axis realism: unabsorbed glycosides that ALSO spawned gut metabolites participate in TrackD (parent glycoside in gut lumen)
    # while their cleaved aglycone participates in TrackB! Both rows are already preserved as distinct InChIKeys.
    dedup_df = dedup_df.sort_values(["compound_tier", "effective_mg_g"], ascending=[True, False]).reset_index(drop=True)

    out_csv = out_dir / "herbal_candidates_tiered.csv"
    dedup_df.to_csv(out_csv, index=False)

    tier_counts = dedup_df["compound_tier"].value_counts().to_dict()
    summary = {
        "engine_mode": engine_mode,
        "n_raw_inputs": len(raw_df),
        "n_pre_dedup_records": len(cand_df),
        "n_unique_compounds": len(dedup_df),
        "n_biotransformed_parents": len(bt_jobs),
        "tier_counts": tier_counts,
        "output_csv": str(out_csv),
    }
    (out_dir / "stage1_metabolism_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    logger.info("Stage 1 완료: 고유 화합물 %d종 | Tier 분포: %s", len(dedup_df), tier_counts)
    return dedup_df, summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage 1: Herbal Gut Metabolism & ADME Tiering Pipeline")
    parser.add_argument("--input-csv", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--bt-jar", type=Path, default=Path("./external/biotransformer/biotransformer-3.0.0.jar"))
    parser.add_argument("--n-steps", type=int, default=2)
    args = parser.parse_args()

    cfg = PipelineConfig(bt_jar_path=args.bt_jar, n_steps=args.n_steps)
    run_stage1_pipeline(args.input_csv, args.out_dir, cfg)


if __name__ == "__main__":
    main()
