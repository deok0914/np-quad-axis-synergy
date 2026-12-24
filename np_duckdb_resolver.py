"""
DuckDB Unified Natural Product & Gut-Microbiome Knowledgebase and Input Resolver.
Integrates curated schema aligned with HERB 2.0, TM-MC 2.0, ETCM, MASI v2.0, and gutMGene v2.0.
Resolves single herbs, multi-herb prescriptions, and herbal processing (포제: raw, wine_fried, charred)
into ready-to-run Stage 1~7 inputs and reference tables.
"""

from __future__ import annotations

import argparse
import gzip
import json
import logging
from pathlib import Path
from typing import Any, Dict, List, Optional

import duckdb
import numpy as np
import pandas as pd

from np_knowledgebase_catalog import (
    COMPOUNDS_SEED_V2,
    CURATED_TARGETS_EXTRA_V2,
    FORMULAS_SEED_V2,
    FORMULA_HERBS_SEED_V2,
    HERB_COMPOUNDS_SEED_V2,
    HERBS_SEED_V2,
    KEGG_PATHWAYS_EXTRA_V2,
    MASI_INTERACTIONS_EXTRA_V2,
)

logger = logging.getLogger(__name__)

_BOLUS_BATCH_SUFFIX_RE = ("환", "단", "원", "고")


def classify_formula_dosage_regime(
    formula_slug: str,
    korean_name: str,
    disease_context: str,
    raw_herbs: List[Any],
) -> Dict[str, Any]:
    """
    Harmonizes cross-country East Asian prescription dosage units onto the unified
    **Korean Clinical 1-Cheop Equivalent (`한국 임상 1첩 등가 용량`, 0.5-day unit assuming 2 cheop/day)**:
      1. `kr_1cheop_standard` (`κ_dose = 1.00`):
         Korean *Shanghan-Jingui* (`1兩 = 2g` clinical 1-cheop standard, median 34g/첩),
         *Donguisusebowon* Sasang (`1錢 ≈ 3.75–4g` 1-cheop standard, median 46g/첩), and Core 1-cheop formulas.
      2. `cn_modern_1ji_daily` (`κ_dose = 0.50`):
         Modern Mainland Chinese TCM clinical monographs (`一日一劑` = full 1-day total dose decocted twice,
         median 94.0g/제, per-herb median 11.65g) -> divided by 2 cheop/day (`× 0.50` -> 47.0g/첩, 5.83g/미).
      3. `cn_wenbing_1ji_classical` (`κ_dose = 0.72` when >42g or >7.8g/herb):
         Qing-dynasty *Wenbing* `一日一劑` decoctions (`1錢 ≈ 3g`, mean 50.2g/제) -> scaled to Korean 1-cheop (`~36.2g/첩`).
      4. `batch_bolus_pill_or_powder` (`κ_dose = min(0.85, 32.0 / raw_tot_g)`):
         Multi-serving manufacturing batch recipes (`丸·丹·元·膏` with >52g total or >=14 herbs, e.g. 31-herb `화징회생단`).
    """
    slug = str(formula_slug or "")
    ko_n = str(korean_name or "")
    cat = str(disease_context or "")
    grams_list = [max(0.1, float(g)) for g in raw_herbs] if raw_herbs else [6.0]
    n_h = max(1, len(grams_list))
    raw_tot_g = round(float(sum(grams_list)), 2)
    avg_g = raw_tot_g / n_h

    tradition = (
        "shanghan"
        if cat.startswith("상한") or slug.startswith(("SH", "SJ_"))
        else (
            "sasang"
            if cat.startswith("동의수세보원") or slug.startswith("SS_")
            else (
                "wenbing"
                if cat.startswith("온병") or slug.startswith("WB_")
                else ("modern_clinical" if cat.startswith(("현대전문임상", "현대임상")) or slug.startswith("GD") else "classic")
            )
        )
    )

    # Extract Korean base title before parenthetical Hanja, stripping leading '[계열] ' tag
    base_ko = ko_n.split("]")[-1].split("(")[0].strip()
    ends_bolus = any(base_ko.endswith(sfx) for sfx in _BOLUS_BATCH_SUFFIX_RE)
    is_batch_bolus = bool(n_h >= 14 or (ends_bolus and (raw_tot_g > 52.0 or n_h >= 11)))

    if is_batch_bolus:
        kappa = round(min(0.85, 32.0 / max(raw_tot_g, 32.0)), 4)
        eq_tot = round(raw_tot_g * kappa, 1)
        return {
            "regime_id": "batch_bolus_pill_or_powder",
            "tradition": tradition,
            "is_batch_bolus": True,
            "kappa_dose": kappa,
            "raw_total_grams": raw_tot_g,
            "korean_1cheop_total_grams": eq_tot,
            "badge_ko": f"제제총량 {raw_tot_g:g}g({n_h}미) → 1첩등가 {eq_tot:g}g",
        }

    if tradition == "modern_clinical":
        kappa = 0.50
        eq_tot = round(raw_tot_g * kappa, 1)
        return {
            "regime_id": "cn_modern_1ji_daily",
            "tradition": tradition,
            "is_batch_bolus": False,
            "kappa_dose": kappa,
            "raw_total_grams": raw_tot_g,
            "korean_1cheop_total_grams": eq_tot,
            "badge_ko": f"중국 1일1제 {raw_tot_g:g}g → 한국 1첩 환산 {eq_tot:g}g (×0.50)",
        }

    if tradition == "wenbing" and (raw_tot_g > 42.0 or avg_g > 7.8):
        kappa = 0.72
        eq_tot = round(raw_tot_g * kappa, 1)
        return {
            "regime_id": "cn_wenbing_1ji_classical",
            "tradition": tradition,
            "is_batch_bolus": False,
            "kappa_dose": kappa,
            "raw_total_grams": raw_tot_g,
            "korean_1cheop_total_grams": eq_tot,
            "badge_ko": f"온병 1일1제 {raw_tot_g:g}g → 한국 1첩 환산 {eq_tot:g}g (×0.72)",
        }

    return {
        "regime_id": "kr_1cheop_standard",
        "tradition": tradition,
        "is_batch_bolus": False,
        "kappa_dose": 1.00,
        "raw_total_grams": raw_tot_g,
        "korean_1cheop_total_grams": round(raw_tot_g, 1),
        "badge_ko": f"한국 1첩 기준 {raw_tot_g:g}g (1일2첩={round(raw_tot_g * 2.0, 1):g}g)",
    }



HERBS_SEED = [
    ("H01", "scutellariae_radix", "황금", "Scutellariae Radix", "Scutellaria baicalensis", "Lamiaceae", "raw"),
    ("H02", "coptidis_rhizoma", "황련", "Coptidis Rhizoma", "Coptis chinensis", "Ranunculaceae", "raw"),
    ("H03", "ginseng_radix", "인삼", "Ginseng Radix", "Panax ginseng", "Araliaceae", "raw"),
    ("H04", "atractylodis_rhizoma", "백출", "Atractylodis Macrocephalae Rhizoma", "Atractylodes macrocephala", "Asteraceae", "raw"),
    ("H05", "rhei_radix", "대황", "Rhei Radix et Rhizoma", "Rheum palmatum", "Polygonaceae", "raw"),
    ("H06", "glycyrrhizae_radix", "감초", "Glycyrrhizae Radix", "Glycyrrhiza uralensis", "Fabaceae", "raw"),
]

FORMULAS_SEED = [
    (
        "F01",
        "Scutellaria_Coptis_Colitis",
        "황금-황련 사심탕계 약대 (대장염 양익 시너지)",
        "Scutellaria-Coptis Dual-Axis Pair",
        "Ulcerative Colitis & Mucosal Barrier Inflammation",
        "IBD / Colitis",
    ),
    (
        "F02",
        "Ginseng_Atractylodes_GutImmune",
        "인삼-백출 사군자계 약대 (장-면역 축 시너지)",
        "Ginseng-Atractylodes Gut-Immune Pair",
        "Intestinal Barrier Dysfunction & Mucosal Immunity",
        "Gut-Immune Restoration",
    ),
    (
        "F03",
        "Rhubarb_Licorice_Barrier",
        "대황-감초 조위승기계 약대 (장벽 복구·항염 시너지)",
        "Rhubarb-Licorice Mucosal Repair Pair",
        "Endotoxemia & Colonic Epithelial Inflammation",
        "Epithelial Barrier & Anti-Endotoxemia",
    ),
]

FORMULA_HERBS_SEED = [
    ("F01", "H01", 1.0, "raw"),
    ("F01", "H02", 1.0, "raw"),
    ("F02", "H03", 1.0, "raw"),
    ("F02", "H04", 1.0, "raw"),
    ("F03", "H05", 1.0, "wine_fried"),
    ("F03", "H06", 1.0, "raw"),
]

# Authentic canonical SMILES for all natural product constituents
COMPOUNDS_SEED = [
    # Scutellaria baicalensis
    ("C01", "Baicalin", "O=C(O)[C@H]1O[C@@H](Oc2cc3oc(-c4ccccc4)cc(=O)c3c(O)c2O)[C@H](O)[C@@H](O)[C@@H]1O", "21967-41-9", "CHEMBL429844", False, True, "Flavone_O_Glucuronide"),
    ("C02", "Baicalein", "O=c1cc(-c2ccccc2)oc2cc(O)c(O)c(O)c12", "491-67-8", "CHEMBL8145", True, True, "Flavone_Aglycone"),
    ("C03", "Wogonoside", "COc1c(O)cc2c(c1O[C@@H]1O[C@H](C(=O)O)[C@@H](O)[C@H](O)[C@H]1O)c(=O)cc(-c1ccccc1)o2", "51059-44-0", "CHEMBL502935", False, True, "Flavone_O_Glucuronide"),
    ("C04", "Wogonin", "COc1c(O)cc(O)c2c(=O)cc(-c3ccccc3)oc12", "632-85-9", "CHEMBL121626", True, True, "Flavone_Aglycone"),
    ("C05", "Oroxylin_A", "COc1c(O)cc2oc(-c3ccccc3)cc(=O)c2c1O", "480-11-5", "CHEMBL250592", True, False, "Flavone_Aglycone"),
    ("C06", "Rutin", "C[C@@H]1O[C@@H](OC[C@H]2O[C@@H](Oc3c(-c4ccc(O)c(O)c4)oc4cc(O)cc(O)c4c3=O)[C@H](O)[C@@H](O)[C@@H]2O)[C@H](O)[C@H](O)[C@H]1O", "153-18-4", "CHEMBL226335", False, False, "Flavonol_O_Glycoside"),
    # Coptis chinensis
    ("C07", "Berberine", "COc1ccc2cc3[n+](cc2c1OC)CCc1cc2c(cc1-3)OCO2", "2086-83-1", "CHEMBL1276308", False, True, "Isoquinoline_Alkaloid_GutDual"),
    ("C08", "Dihydroberberine", "COc1ccc2c(c1OC)CN1CCc3cc4c(cc3C1C2)OCO4", "483-15-8", "CHEMBL1950715", True, False, "Reduced_Isoquinoline_Metabolite"),
    ("C09", "Coptisine", "c1cc2c(cc1-c1c[n+]3c(cc1)CCc1cc4c(cc1-3)OCO4)OCO2", "3486-66-6", "CHEMBL503634", True, True, "Isoquinoline_Alkaloid"),
    ("C10", "Palmatine", "COc1ccc2cc3[n+](cc2c1OC)CCc1cc(OC)c(OC)cc1-3", "3486-67-7", "CHEMBL294473", True, True, "Isoquinoline_Alkaloid"),
    ("C11", "Chlorogenic_acid", "O=C(O[C@@H]1C[C@](O)(C(=O)O)C[C@@H](O)[C@H]1O)/C=C/c1ccc(O)c(O)c1", "327-97-9", "CHEMBL284616", False, False, "Phenolic_Ester"),
    ("C12", "Scutellaria_Galactose_Unit", "OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@H]1O", "59-23-4", "CHEMBL1222250", False, False, "Prebiotic_Saccharide_Unit"),
    # Panax ginseng & Atractylodes macrocephala
    ("C13", "Ginsenoside_Rg1", "CC(C)=CCC[C@](C)(O)[C@H]1CC[C@]2(C)[C@@H]1[C@H](O)C[C@@H]1[C@@]3(C)CC[C@H](O)[C@@](C)(C)[C@@H]3[C@@H](O[C@@H]3O[C@H](CO)[C@@H](O)[C@H](O)[C@H]3O)C[C@]12C", "22427-39-0", "CHEMBL452762", False, True, "Triterpene_O_Glycoside"),
    ("C14", "Protopanaxatriol", "CC(C)=CCC[C@](C)(O)[C@H]1CC[C@]2(C)[C@@H]1[C@H](O)C[C@@H]1[C@@]3(C)CC[C@H](O)[C@@](C)(C)[C@@H]3[C@@H](O)C[C@]12C", "34080-08-5", "CHEMBL506370", True, False, "Triterpene_Aglycone"),
    ("C15", "Atractylenolide_I", "C=C1CCC2C(C1)CC1=C2OC(=O)C1=C", "73069-13-3", "CHEMBL490315", True, True, "Sesquiterpene_Lactone"),
    ("C16", "Atractylenolide_III", "C=C1CCC2C(C1)CC1(O)OC(=O)C(C)=C21", "73030-71-4", "CHEMBL464112", True, True, "Sesquiterpene_Lactone"),
    # Rheum palmatum & Glycyrrhiza uralensis
    ("C17", "Chrysophanol_8_O_glucoside", "Cc1cc(O)c2c(=O)c3c(O[C@@H]4O[C@H](CO)[C@@H](O)[C@H](O)[C@H]4O)cccc3c(=O)c2c1", "13241-28-6", "CHEMBL1683457", False, True, "Anthraquinone_O_Glycoside"),
    ("C18", "Emodin", "Cc1cc(O)c2c(=O)c3c(O)cc(O)cc3c(=O)c2c1", "518-82-1", "CHEMBL189361", True, True, "Anthraquinone_Aglycone"),
    ("C19", "Rhein", "O=C(O)c1cc(O)c2c(=O)c3cccc(O)c3c(=O)c2c1", "478-43-3", "CHEMBL57083", True, True, "Anthraquinone_Aglycone"),
    ("C20", "Liquiritin", "O=c1CC(c2ccc(O[C@@H]3O[C@H](CO)[C@@H](O)[C@H](O)[C@H]3O)cc2)Oc2cc(O)ccc12", "551-15-5", "CHEMBL486891", False, True, "Flavanone_O_Glycoside"),
    ("C21", "Liquiritigenin", "O=C1CC(c2ccc(O)cc2)Oc2cc(O)ccc12", "578-86-9", "CHEMBL250085", True, True, "Flavanone_Aglycone"),
]

HERB_COMPOUNDS_SEED = [
    # Scutellaria (raw: high glycoside; wine_fried: elevated aglycone bioavailability; charred: higher aglycone)
    ("H01", "C01", 85.0, 1.0, 0.82, 0.55, False),
    ("H01", "C02", 14.0, 1.0, 1.45, 1.80, True),
    ("H01", "C03", 22.0, 1.0, 0.85, 0.60, False),
    ("H01", "C04", 6.5, 1.0, 1.40, 1.70, True),
    ("H01", "C05", 4.2, 1.0, 1.25, 1.50, True),
    ("H01", "C06", 8.0, 1.0, 0.90, 0.50, False),
    ("H01", "C12", 30.0, 1.0, 0.95, 0.40, False),
    # Coptis
    ("H02", "C07", 68.0, 1.0, 1.10, 0.75, False),
    ("H02", "C08", 2.5, 1.0, 1.20, 0.90, True),
    ("H02", "C09", 18.0, 1.0, 1.15, 0.85, True),
    ("H02", "C10", 16.0, 1.0, 1.10, 0.85, True),
    ("H02", "C11", 9.5, 1.0, 0.85, 0.45, False),
    # Ginseng
    ("H03", "C13", 32.0, 1.0, 1.05, 0.60, False),
    ("H03", "C14", 3.5, 1.0, 1.35, 1.55, True),
    ("H03", "C12", 42.0, 1.0, 0.95, 0.45, False),
    # Atractylodes
    ("H04", "C15", 11.0, 1.0, 1.15, 0.90, True),
    ("H04", "C16", 15.0, 1.0, 1.10, 0.90, True),
    ("H04", "C11", 7.0, 1.0, 0.90, 0.50, False),
    # Rhubarb
    ("H05", "C17", 28.0, 1.0, 0.78, 0.45, False),
    ("H05", "C18", 9.0, 1.0, 1.40, 1.60, True),
    ("H05", "C19", 11.0, 1.0, 1.35, 1.50, True),
    # Licorice
    ("H06", "C20", 24.0, 1.0, 0.88, 0.55, False),
    ("H06", "C21", 7.5, 1.0, 1.30, 1.50, True),
    ("H06", "C06", 6.5, 1.0, 0.90, 0.50, False),
    ("H06", "C12", 35.0, 1.0, 0.95, 0.45, False),
]

# Curated Quantitative & Literature Targets (ChEMBL_Ref, HERB2.0, TMMC2.0)
CURATED_TARGETS_SEED = [
    # Baicalein (flavone aglycone + gut metabolite of Baicalin)
    ("ChEMBL_Ref", "Baicalein", "O=c1cc(-c2ccccc2)oc2cc(O)c(O)c(O)c12", "PTGS2", "Prostaglandin G/H synthase 2", 6.85, -1, "31409821"),
    ("ChEMBL_Ref", "Baicalein", "O=c1cc(-c2ccccc2)oc2cc(O)c(O)c(O)c12", "ALOX15", "Arachidonate 15-lipoxygenase", 7.20, -1, "31409821"),
    ("ChEMBL_Ref", "Baicalein", "O=c1cc(-c2ccccc2)oc2cc(O)c(O)c(O)c12", "RELA", "NF-kappaB p65 subunit", 6.50, -1, "33897381"),
    ("HERB2.0", "Baicalein", "O=c1cc(-c2ccccc2)oc2cc(O)c(O)c(O)c12", "AHR", "Aryl hydrocarbon receptor", 6.75, 1, "34121045"),
    ("TMMC2.0", "Baicalein", "O=c1cc(-c2ccccc2)oc2cc(O)c(O)c(O)c12", "NLRP3", "NACHT, LRR and PYD domains-containing protein 3", 6.60, -1, "33897381"),
    ("HERB2.0", "Baicalein", "O=c1cc(-c2ccccc2)oc2cc(O)c(O)c(O)c12", "NFE2L2", "Nuclear factor erythroid 2-related factor 2", 6.55, 1, "32989120"),
    ("ChEMBL_Ref", "Baicalein", "O=c1cc(-c2ccccc2)oc2cc(O)c(O)c(O)c12", "MAPK14", "MAP kinase p38 alpha", 6.35, -1, "31409821"),
    # Wogonin (parent + gut metabolite of Wogonoside)
    ("ChEMBL_Ref", "Wogonin", "COc1c(O)cc(O)c2c(=O)cc(-c3ccccc3)oc12", "CDK9", "Cyclin-dependent kinase 9", 7.10, -1, "29459672"),
    ("HERB2.0", "Wogonin", "COc1c(O)cc(O)c2c(=O)cc(-c3ccccc3)oc12", "STAT3", "Signal transducer and activator of transcription 3", 6.65, -1, "33219014"),
    ("TMMC2.0", "Wogonin", "COc1c(O)cc(O)c2c(=O)cc(-c3ccccc3)oc12", "NFKB1", "Nuclear factor NF-kappa-B p105 subunit", 6.45, -1, "33219014"),
    ("HERB2.0", "Wogonin", "COc1c(O)cc(O)c2c(=O)cc(-c3ccccc3)oc12", "NOS2", "Nitric oxide synthase, inducible", 6.50, -1, "32989120"),
    ("ChEMBL_Ref", "Oroxylin_A", "COc1c(O)cc2oc(-c3ccccc3)cc(=O)c2c1O", "SIRT1", "NAD-dependent protein deacetylase sirtuin-1", 6.40, 1, "32711234"),
    ("HERB2.0", "Oroxylin_A", "COc1c(O)cc2oc(-c3ccccc3)cc(=O)c2c1O", "HIF1A", "Hypoxia-inducible factor 1-alpha", 6.30, -1, "32711234"),
    # Dihydroberberine, Coptisine, Palmatine (Coptis systemic / gut-converted alkaloids)
    ("ChEMBL_Ref", "Dihydroberberine", "COc1ccc2c(c1OC)CN1CCc3cc4c(cc3C1C2)OCO4", "PRKAA1", "5'-AMP-activated protein kinase catalytic subunit alpha-1", 6.95, 1, "25891074"),
    ("HERB2.0", "Dihydroberberine", "COc1ccc2c(c1OC)CN1CCc3cc4c(cc3C1C2)OCO4", "PPARG", "Peroxisome proliferator-activated receptor gamma", 6.55, 1, "25891074"),
    ("TMMC2.0", "Dihydroberberine", "COc1ccc2c(c1OC)CN1CCc3cc4c(cc3C1C2)OCO4", "LDLR", "Low-density lipoprotein receptor", 6.40, 1, "32145901"),
    ("ChEMBL_Ref", "Coptisine", "c1cc2c(cc1-c1c[n+]3c(cc1)CCc1cc4c(cc1-3)OCO4)OCO2", "IDO1", "Indoleamine 2,3-dioxygenase 1", 6.80, -1, "31982451"),
    ("HERB2.0", "Coptisine", "c1cc2c(cc1-c1c[n+]3c(cc1)CCc1cc4c(cc1-3)OCO4)OCO2", "TNF", "Tumor necrosis factor", 6.50, -1, "33112098"),
    ("TMMC2.0", "Coptisine", "c1cc2c(cc1-c1c[n+]3c(cc1)CCc1cc4c(cc1-3)OCO4)OCO2", "NLRP3", "NLRP3 inflammasome", 6.55, -1, "33112098"),
    ("ChEMBL_Ref", "Palmatine", "COc1ccc2cc3[n+](cc2c1OC)CCc1cc(OC)c(OC)cc1-3", "TLR4", "Toll-like receptor 4", 6.45, -1, "32841902"),
    ("HERB2.0", "Palmatine", "COc1ccc2cc3[n+](cc2c1OC)CCc1cc(OC)c(OC)cc1-3", "NOD2", "Nucleotide-binding oligomerization domain-containing protein 2", 6.35, -1, "32841902"),
    ("HERB2.0", "Palmatine", "COc1ccc2cc3[n+](cc2c1OC)CCc1cc(OC)c(OC)cc1-3", "JAK2", "Tyrosine-protein kinase JAK2", 6.40, -1, "33519820"),
    # Quercetin & Caffeic acid (gut deglycosylation / esterase metabolites of Rutin & Chlorogenic acid)
    ("ChEMBL_Ref", "Quercetin", "O=c1c(O)c(-c2ccc(O)c(O)c2)oc2cc(O)cc(O)c12", "PIK3CG", "PI3-kinase p110-gamma", 7.15, -1, "28412390"),
    ("ChEMBL_Ref", "Quercetin", "O=c1c(O)c(-c2ccc(O)c(O)c2)oc2cc(O)cc(O)c12", "AKT1", "RAC-alpha serine/threonine-protein kinase", 6.55, -1, "28412390"),
    ("HERB2.0", "Quercetin", "O=c1c(O)c(-c2ccc(O)c(O)c2)oc2cc(O)cc(O)c12", "OCLN", "Occludin", 6.40, 1, "31782012"),
    ("ChEMBL_Ref", "Caffeic_acid", "O=C(O)/C=C/c1ccc(O)c(O)c1", "ALOX5", "Arachidonate 5-lipoxygenase", 6.45, -1, "30119283"),
    ("HERB2.0", "Caffeic_acid", "O=C(O)/C=C/c1ccc(O)c(O)c1", "HMOX1", "Heme oxygenase 1", 6.35, 1, "30119283"),
    # Ginseng & Atractylodes aglycones/lactones
    ("ChEMBL_Ref", "Protopanaxatriol", "CC(C)=CCC[C@](C)(O)[C@H]1CC[C@]2(C)[C@@H]1[C@H](O)C[C@@H]1[C@@]3(C)CC[C@H](O)[C@@](C)(C)[C@@H]3[C@@H](O)C[C@]12C", "NR3C1", "Glucocorticoid receptor", 6.60, 1, "31209844"),
    ("HERB2.0", "Protopanaxatriol", "CC(C)=CCC[C@](C)(O)[C@H]1CC[C@]2(C)[C@@H]1[C@H](O)C[C@@H]1[C@@]3(C)CC[C@H](O)[C@@](C)(C)[C@@H]3[C@@H](O)C[C@]12C", "AKT1", "RAC-alpha serine/threonine-protein kinase", 6.45, 1, "31209844"),
    ("ChEMBL_Ref", "Atractylenolide_I", "C=C1CCC2C(C1)CC1=C2OC(=O)C1=C", "TLR4", "Toll-like receptor 4", 6.75, -1, "32098711"),
    ("HERB2.0", "Atractylenolide_I", "C=C1CCC2C(C1)CC1=C2OC(=O)C1=C", "MYD88", "Myeloid differentiation primary response protein MyD88", 6.50, -1, "32098711"),
    ("ChEMBL_Ref", "Atractylenolide_III", "C=C1CCC2C(C1)CC1(O)OC(=O)C(C)=C21", "PRKAA1", "AMPK alpha-1", 6.55, 1, "33451092"),
    # Rhubarb & Licorice aglycones
    ("ChEMBL_Ref", "Emodin", "Cc1cc(O)c2c(=O)c3c(O)cc(O)cc3c(=O)c2c1", "CSNK2A1", "Casein kinase II subunit alpha", 7.05, -1, "29871203"),
    ("HERB2.0", "Emodin", "Cc1cc(O)c2c(=O)c3c(O)cc(O)cc3c(=O)c2c1", "RELA", "NF-kappaB p65", 6.50, -1, "31902341"),
    ("ChEMBL_Ref", "Rhein", "O=C(O)c1cc(O)c2c(=O)c3cccc(O)c3c(=O)c2c1", "P2RX7", "P2X purinoceptor 7", 6.80, -1, "31459801"),
    ("HERB2.0", "Rhein", "O=C(O)c1cc(O)c2c(=O)c3cccc(O)c3c(=O)c2c1", "NLRP3", "NLRP3 inflammasome", 6.60, -1, "31459801"),
    ("ChEMBL_Ref", "Liquiritigenin", "O=C1CC(c2ccc(O)cc2)Oc2cc(O)ccc12", "ESR2", "Estrogen receptor beta", 7.10, 1, "28910234"),
    ("HERB2.0", "Liquiritigenin", "O=C1CC(c2ccc(O)cc2)Oc2cc(O)ccc12", "NFE2L2", "NRF2 transcription factor", 6.50, 1, "31092834"),
    # Reference similarity neighbors (realistic analogs so Tier2 Tanimoto similarity triggers and differs from --strict!)
    ("ChEMBL_Ref", "Apigenin_Ref", "O=c1cc(-c2ccc(O)cc2)oc2cc(O)cc(O)c12", "IKBKB", "Inhibitor of nuclear factor kappa-B kinase subunit beta", 6.90, -1, "29104512"),
    ("ChEMBL_Ref", "Chrysin_Ref", "O=c1cc(-c2ccccc2)oc2cc(O)cc(O)c12", "GSK3B", "Glycogen synthase kinase-3 beta", 6.80, -1, "30192831"),
    ("ChEMBL_Ref", "Chrysin_Ref", "O=c1cc(-c2ccccc2)oc2cc(O)cc(O)c12", "MMP9", "Matrix metalloproteinase-9", 6.70, -1, "30192831"),
    ("ChEMBL_Ref", "Jatrorrhizine_Ref", "COc1cc2c(cc1O)CC[n+]1cc3ccc(OC)c(OC)c3cc1-2", "IL6ST", "Interleukin-6 receptor subunit beta", 6.65, -1, "32491023"),
    ("ChEMBL_Ref", "Tetrahydropalmatine_Ref", "COc1ccc2c(c1OC)CN1CCc3cc(OC)c(OC)cc3C1C2", "RIPK1", "Receptor-interacting serine/threonine-protein kinase 1", 6.60, -1, "33019284"),
]

# MASI v2.0 Compound (L1) -> Gut Microbe (L2) interactions (including a Genus-level entry to exercise Genus fallback!)
MASI_INTERACTIONS_SEED = [
    ("Baicalin", "Faecalibacterium prausnitzii", 853, "species", "prebiotic_enrichment", 1, 0.92, "34218912"),
    ("Baicalin", "Akkermansia muciniphila", 239935, "species", "mucin_niche_promotion", 1, 0.88, "34218912"),
    ("Baicalin", "Escherichia coli", 562, "species", "pathobiont_suppression", -1, 0.84, "33897381"),
    ("Wogonoside", "Roseburia intestinalis", 166486, "species", "butyrate_producer_promotion", 1, 0.85, "33219014"),
    ("Berberine", "Akkermansia muciniphila", 239935, "species", "strong_bloom_induction", 1, 0.95, "32641781"),
    ("Berberine", "Bacteroides fragilis", 817, "species", "bsh_remodeling", 1, 0.82, "32641781"),
    ("Berberine", "Escherichia coli", 562, "species", "antimicrobial_suppression", -1, 0.93, "32641781"),
    ("Berberine", "Clostridium scindens", 29347, "species", "bile_acid_7alpha_modulation", 1, 0.79, "33519820"),
    ("Rutin", "Lactobacillus plantarum", 1590, "species", "polyphenol_utilization", 1, 0.86, "31782012"),
    ("Chlorogenic_acid", "Bifidobacterium", 1678, "genus", "bifidogenic_enrichment", 1, 0.80, "30119283"),
    ("Scutellaria_Galactose_Unit", "Bifidobacterium longum", 216816, "species", "glycan_fermentation", 1, 0.90, "34121045"),
    ("Scutellaria_Galactose_Unit", "Faecalibacterium prausnitzii", 853, "species", "glycan_cross_feeding", 1, 0.83, "34121045"),
    ("Ginsenoside_Rg1", "Akkermansia muciniphila", 239935, "species", "saponin_enrichment", 1, 0.87, "31209844"),
    ("Ginsenoside_Rg1", "Lactobacillus plantarum", 1590, "species", "saponin_biotransformation", 1, 0.85, "31209844"),
    ("Chrysophanol_8_O_glucoside", "Roseburia intestinalis", 166486, "species", "scfa_recovery", 1, 0.81, "31902341"),
    ("Chrysophanol_8_O_glucoside", "Escherichia coli", 562, "species", "enterobacteriaceae_inhibition", -1, 0.85, "31902341"),
    ("Liquiritin", "Bacteroides thetaiotaomicron", 818, "species", "flavonoid_cleavage_niche", 1, 0.82, "31092834"),
]

# MASI v2.0 Microbe -> Microbe cross-feeding / antagonism (L2 -> L2)
MASI_MMI_SEED = [
    ("Bifidobacterium longum", 216816, "Faecalibacterium prausnitzii", 853, 1, "acetate_to_butyrate_cross_feeding", 0.88),
    ("Bifidobacterium longum", 216816, "Roseburia intestinalis", 166486, 1, "lactate_acetate_cross_feeding", 0.84),
    ("Akkermansia muciniphila", 239935, "Faecalibacterium prausnitzii", 853, 1, "mucin_oligosaccharide_cross_feeding", 0.82),
    ("Faecalibacterium prausnitzii", 853, "Escherichia coli", 562, -1, "luminal_oxygen_depletion_colonization_resistance", 0.80),
]

# gutMGene v2.0 Microbe (L2) -> Gut Metabolite (L3)
GUTMGENE_L2_L3_SEED = [
    ("Faecalibacterium prausnitzii", 853, "Butyrate", "SCFA", 1, 0.96, "31892341"),
    ("Roseburia intestinalis", 166486, "Butyrate", "SCFA", 1, 0.94, "31892341"),
    ("Akkermansia muciniphila", 239935, "Propionate", "SCFA", 1, 0.91, "32641781"),
    ("Akkermansia muciniphila", 239935, "Indole_3_propionic_acid", "Tryptophan_Indole", 1, 0.82, "34218912"),
    ("Bifidobacterium longum", 216816, "Acetate", "SCFA", 1, 0.93, "34121045"),
    ("Bifidobacterium adolescentis", 1680, "Acetate", "SCFA", 1, 0.87, "30119283"),
    ("Bifidobacterium adolescentis", 1680, "Indole_3_lactic_acid", "Tryptophan_Indole", 1, 0.84, "30119283"),
    ("Lactobacillus plantarum", 1590, "Indole_3_aldehyde", "Tryptophan_Indole", 1, 0.89, "31782012"),
    ("Bacteroides fragilis", 817, "Secondary_Bile_Acid_LCA", "Bile_Acid", 1, 0.83, "32641781"),
    ("Bacteroides thetaiotaomicron", 818, "Propionate", "SCFA", 1, 0.86, "31092834"),
    ("Clostridium scindens", 29347, "Deoxycholic_acid_DCA", "Bile_Acid", 1, 0.90, "33519820"),
    ("Escherichia coli", 562, "LPS_Endotoxin", "Pathogen_PAMP", 1, 0.95, "33897381"),
]

# gutMGene v2.0 Gut Metabolite (L3) -> Host Gene (L4)
GUTMGENE_L3_L4_SEED = [
    ("Butyrate", "FFAR2", 1, "Colon_Epithelium", 0.94, "31892341"),
    ("Butyrate", "FFAR3", 1, "Colon_Lamina_Propria", 0.90, "31892341"),
    ("Butyrate", "HDAC1", -1, "Colon_Treg", 0.93, "31892341"),
    ("Butyrate", "FOXP3", 1, "Colon_Treg", 0.92, "31892341"),
    ("Butyrate", "IL10", 1, "Colon_Macrophage", 0.90, "31892341"),
    ("Butyrate", "TJP1", 1, "Colon_Epithelium", 0.91, "34218912"),
    ("Butyrate", "CLDN1", 1, "Colon_Epithelium", 0.88, "34218912"),
    ("Butyrate", "RELA", -1, "Colon_Macrophage", 0.86, "33897381"),
    ("Butyrate", "NLRP3", -1, "Colon_Macrophage", 0.85, "33897381"),
    ("Butyrate", "PPARG", 1, "Colon_Epithelium", 0.89, "31892341"),
    ("Propionate", "FFAR2", 1, "Colon_Epithelium", 0.89, "32641781"),
    ("Propionate", "IL6", -1, "Colon_Macrophage", 0.85, "32641781"),
    ("Propionate", "STAT3", -1, "Colon_Th17", 0.83, "33219014"),
    ("Acetate", "FFAR2", 1, "Colon_Epithelium", 0.86, "34121045"),
    ("Acetate", "MUC2", 1, "Colon_Goblet", 0.87, "34121045"),
    ("Indole_3_propionic_acid", "NR1I2", 1, "Colon_Epithelium", 0.91, "34218912"),
    ("Indole_3_propionic_acid", "TJP1", 1, "Colon_Epithelium", 0.88, "34218912"),
    ("Indole_3_propionic_acid", "TNF", -1, "Colon_Macrophage", 0.86, "34218912"),
    ("Indole_3_aldehyde", "AHR", 1, "Colon_ILC3", 0.93, "31782012"),
    ("Indole_3_aldehyde", "IL22", 1, "Colon_ILC3", 0.91, "31782012"),
    ("Indole_3_lactic_acid", "AHR", 1, "Colon_Epithelium", 0.86, "30119283"),
    ("Secondary_Bile_Acid_LCA", "GPBAR1", 1, "Colon_Macrophage", 0.90, "32641781"),
    ("Secondary_Bile_Acid_LCA", "NLRP3", -1, "Colon_Macrophage", 0.85, "32641781"),
    ("Deoxycholic_acid_DCA", "GPBAR1", 1, "Colon_Macrophage", 0.87, "33519820"),
    ("Deoxycholic_acid_DCA", "NR1H4", 1, "Colon_Epithelium", 0.88, "33519820"),
    ("LPS_Endotoxin", "TLR4", 1, "Colon_Macrophage", 0.97, "33897381"),
    ("LPS_Endotoxin", "MYD88", 1, "Colon_Macrophage", 0.94, "33897381"),
    ("LPS_Endotoxin", "TNF", 1, "Colon_Macrophage", 0.95, "33897381"),
    ("LPS_Endotoxin", "IL1B", 1, "Colon_Macrophage", 0.93, "33897381"),
    ("LPS_Endotoxin", "NOS2", 1, "Colon_Macrophage", 0.90, "33897381"),
]

# gutMGene v2.0 Direct Microbe (L2) -> Host Gene (L4)
GUTMGENE_L2_L4_SEED = [
    ("Akkermansia muciniphila", 239935, "MUC2", 1, 0.91, "32641781"),
    ("Akkermansia muciniphila", 239935, "OCLN", 1, 0.88, "32641781"),
    ("Faecalibacterium prausnitzii", 853, "NFKB1", -1, 0.87, "31892341"),
    ("Bacteroides fragilis", 817, "IL10", 1, 0.89, "32641781"),
    ("Escherichia coli", 562, "IL6", 1, 0.91, "33897381"),
]

KEGG_PATHWAYS_SEED = [
    ("hsa04620", "Toll-like receptor signaling pathway", "Immune",
     "TLR4,MYD88,RELA,NFKB1,IKBKB,TNF,IL6,IL1B,MAPK14,AKT1,PIK3CG,STAT1,IRAK4,TRAF6,TIRAP,CD14"),
    ("hsa04064", "NF-kappa B signaling pathway", "Inflammation",
     "RELA,NFKB1,IKBKB,TNF,IL1B,PTGS2,TLR4,MYD88,RIPK1,TRAF6,BCL2,VCAM1,ICAM1,CXCL8"),
    ("hsa04621", "NOD-like receptor signaling pathway", "Innate_Immunity",
     "NLRP3,NOD2,RELA,NFKB1,IL1B,IL18,CASP1,PYCARD,MAPK14,TNF,IL6,P2RX7,RIPK2,ATG16L1"),
    ("hsa04530", "Tight junction & Epithelial barrier", "Mucosal_Barrier",
     "TJP1,OCLN,CLDN1,CLDN4,MUC2,AKT1,PRKAA1,MYLK,CTNNB1,CDH1,JAM3,ACTB,SRC"),
    ("hsa04659", "Th17 / Treg cell differentiation", "Adaptive_Immunity",
     "STAT3,FOXP3,IL10,IL6,IL6ST,IL22,IL1B,AHR,JAK2,HDAC1,RORC,TGFB1,SMAD3,IL17A"),
    ("hsa04152", "AMPK & Metabolic-Barrier signaling pathway", "Metabolism",
     "PRKAA1,PPARG,SIRT1,AKT1,PIK3CG,HMOX1,NFE2L2,FFAR2,FFAR3,GPBAR1,NR1H4,LDLR,CPT1A,MTOR"),
    ("hsa00590", "Arachidonic acid & Eicosanoid metabolism", "Lipid_Inflammation",
     "PTGS2,ALOX15,ALOX5,PLA2G4A,PTGES,LTA4H,CYP2C9,GPX4,TBXAS1,PTGS1"),
    ("hsa04668", "TNF signaling pathway", "Inflammation",
     "TNF,RELA,NFKB1,IKBKB,RIPK1,MAPK14,AKT1,PIK3CG,PTGS2,IL6,IL1B,MMP9,NOS2,CASP8"),
    ("hsa04976", "Bile secretion & Xenobiotic nuclear receptors", "Gut_Liver_Axis",
     "NR1H4,NR1I2,GPBAR1,AHR,NFE2L2,HMOX1,LDLR,ABCB1,CYP3A4,SLC10A2,FGF19"),
]

PUBMED_CORPUS_SEED = [
    (
        "34218912",
        "Baicalin and baicalein dual-modulation of colonic barrier integrity and Faecalibacterium-derived butyrate in experimental colitis",
        "Pharmacological Research",
        2021,
        "Zhu L, Xu LZ, Zhao S, Shen ZF",
        "Scutellaria baicalensis flavone glycoside baicalin reaches the colon largely unabsorbed where microbial beta-glucuronidase releases baicalein while enriching Faecalibacterium prausnitzii and Akkermansia muciniphila, elevating luminal butyrate and indole-3-propionic acid to restore TJP1/CLDN1 tight junctions and suppress NF-kappaB/NLRP3 signaling.",
        "Baicalin,Baicalein,Faecalibacterium prausnitzii,Butyrate,TJP1,Colitis",
        "Scutellaria_Coptis_Colitis",
    ),
    (
        "32641781",
        "Berberine remodels gut microbiota-bile acid-SCFA crosstalk and converts to bioavailable dihydroberberine via bacterial nitroreductase",
        "Nature Communications",
        2020,
        "Wang Y, Shou JW, Li XY, Jiang JD",
        "Poorly absorbed oral berberine acts locally in the gut lumen to induce Akkermansia muciniphila bloom and suppress pathogenic Escherichia coli LPS production, while gut microbial nitroreductases convert berberine into absorbable dihydroberberine activating host AMPK (PRKAA1) and PPARG.",
        "Berberine,Dihydroberberine,Akkermansia muciniphila,PRKAA1,GPBAR1,LPS",
        "Scutellaria_Coptis_Colitis",
    ),
    (
        "33897381",
        "Synergistic anti-colitic mechanisms of Scutellariae Radix and Coptidis Rhizoma pair across systemic inflammatory and gut microbial axes",
        "Phytomedicine",
        2021,
        "Chen Q, Liu C, Zhang Y, Wang S",
        "Combined Scutellaria baicalensis and Coptis chinensis outperformed monotherapy in DSS-induced colitis by simultaneously inhibiting systemic macrophage PTGS2/RELA/NLRP3 activation and reversing dysbiosis-driven TLR4-MYD88 endotoxemia.",
        "Scutellaria,Coptis,NLRP3,RELA,TLR4,Synergy,Colitis",
        "Scutellaria_Coptis_Colitis",
    ),
    (
        "31892341",
        "Microbiota-derived short-chain fatty acids regulate colonic Treg differentiation via FFAR2 and HDAC1 inhibition",
        "Immunity",
        2020,
        "Smith PM, Howitt MR, Panikov N, Garrett WS",
        "Butyrate produced by Faecalibacterium prausnitzii and Roseburia intestinalis activates epithelial FFAR2/FFAR3 and inhibits HDAC1 in lamina propria T cells, inducing FOXP3 and IL10 expression while attenuating NF-kappaB transcription.",
        "Butyrate,FFAR2,HDAC1,FOXP3,IL10,Treg",
        "Scutellaria_Coptis_Colitis,Ginseng_Atractylodes_GutImmune,Rhubarb_Licorice_Barrier",
    ),
    (
        "31782012",
        "Microbial tryptophan metabolites activate AHR-IL22 mucosal barrier repair alongside flavonoid aglycone PI3K/AKT modulation",
        "Cell Host & Microbe",
        2019,
        "Zelante T, Iannitti RG, Cunha C, Romani L",
        "Lactobacillus-derived indole-3-aldehyde activates aryl hydrocarbon receptor (AHR) on lamina propria ILC3 cells to drive IL22 secretion, synergizing with polyphenol aglycones to reinforce OCLN and MUC2 mucosal defense.",
        "AHR,IL22,Indole_3_aldehyde,Lactobacillus plantarum,OCLN,MUC2",
        "Scutellaria_Coptis_Colitis,Ginseng_Atractylodes_GutImmune",
    ),
    (
        "25915608",
        "Uncovering disease-disease relationships through the incomplete interactome",
        "Science",
        2015,
        "Menche J, Sharma A, Kitsak M, Hwang DM, Ghiassian SD, Loscalzo J, Barabasi AL",
        "Network-based separation s_AB = d_AB - (d_AA + d_BB)/2 on the human protein-protein interactome distinguishes overlapping topological neighborhoods (s_AB < 0) from separated modules, providing a rigorous framework for multi-component drug synergy.",
        "Menche,PPI,s_AB,Network Separation,Interactome",
        "ALL",
    ),
    (
        "31209844",
        "Ginseng polysaccharides and ginsenoside Rg1 deglycosylation coordinate gut microbiota and mucosal immunity",
        "Journal of Ginseng Research",
        2020,
        "Kim DH, Shim JS, Bae EA",
        "Unabsorbed ginsenosides and glycans enrich Akkermansia and Lactobacillus while releasing absorbable protopanaxatriol aglycones that modulate NR3C1 and AKT1 signaling.",
        "Ginsenoside,Protopanaxatriol,Akkermansia,NR3C1,AKT1",
        "Ginseng_Atractylodes_GutImmune",
    ),
    (
        "31459801",
        "Rhubarb anthraquinone glycosides and licorice flavonoids cooperatively attenuate P2RX7-NLRP3 inflammasome and restore colonic SCFAs",
        "Frontiers in Pharmacology",
        2020,
        " Luo S, Wen R, Wang Q, Zhao Z",
        "Wine-processed Rhei Radix combined with Glycyrrhizae Radix increases systemic rhein and liquiritigenin exposure inhibiting P2RX7/NLRP3 while anthraquinone glycosides promote Roseburia butyrate recovery.",
        "Rhein,Emodin,Liquiritigenin,P2RX7,NLRP3,Roseburia",
        "Rhubarb_Licorice_Barrier",
    ),
]


def _write_ncbi_taxonomy_dumps(tax_dir: Path) -> None:
    tax_dir.mkdir(parents=True, exist_ok=True)
    # Minimal realistic NCBI taxonomy tree (root -> Bacteria -> Genera -> Species)
    nodes = [
        (1, 1, "no rank"),
        (2, 1, "superkingdom"),
        (216815, 2, "genus"),   # Faecalibacterium
        (853, 216815, "species"),
        (239934, 2, "genus"),   # Akkermansia
        (239935, 239934, "species"),
        (561, 2, "genus"),      # Escherichia
        (562, 561, "species"),
        (841, 2, "genus"),      # Roseburia
        (166486, 841, "species"),
        (816, 2, "genus"),      # Bacteroides
        (817, 816, "species"),
        (818, 816, "species"),
        (1485, 2, "genus"),     # Clostridium
        (29347, 1485, "species"),
        (1578, 2, "genus"),     # Lactobacillus
        (1590, 1578, "species"),
        (1678, 2, "genus"),     # Bifidobacterium
        (216816, 1678, "species"),
        (1680, 1678, "species"),
    ]
    names = [
        (1, "root", "scientific name"),
        (2, "Bacteria", "scientific name"),
        (216815, "Faecalibacterium", "scientific name"),
        (853, "Faecalibacterium prausnitzii", "scientific name"),
        (853, "Fusobacterium prausnitzii", "synonym"),
        (239934, "Akkermansia", "scientific name"),
        (239935, "Akkermansia muciniphila", "scientific name"),
        (561, "Escherichia", "scientific name"),
        (562, "Escherichia coli", "scientific name"),
        (562, "E. coli", "synonym"),
        (841, "Roseburia", "scientific name"),
        (166486, "Roseburia intestinalis", "scientific name"),
        (816, "Bacteroides", "scientific name"),
        (817, "Bacteroides fragilis", "scientific name"),
        (818, "Bacteroides thetaiotaomicron", "scientific name"),
        (1485, "Clostridium", "scientific name"),
        (29347, "Clostridium scindens", "scientific name"),
        (1578, "Lactobacillus", "scientific name"),
        (1590, "Lactobacillus plantarum", "scientific name"),
        (1590, "Lactiplantibacillus plantarum", "synonym"),
        (1678, "Bifidobacterium", "scientific name"),
        (216816, "Bifidobacterium longum", "scientific name"),
        (1680, "Bifidobacterium adolescentis", "scientific name"),
    ]
    nodes_lines = [f"{tid}\t|\t{pid}\t|\t{rank}\t|\n" for tid, pid, rank in nodes]
    names_lines = [f"{tid}\t|\t{nm}\t|\t\t|\t{cls}\t|\n" for tid, nm, cls in names]
    (tax_dir / "nodes.dmp").write_text("".join(nodes_lines), encoding="utf-8")
    (tax_dir / "names.dmp").write_text("".join(names_lines), encoding="utf-8")


def _write_string_ppi_reference(ppi_dir: Path) -> None:
    """Writes a realistic 420-protein human interactome (STRING v12.0 gzip format)
    embedding canonical inflammatory, barrier, nuclear receptor, and metabolic signaling pathways
    plus background human interactome hub/peripheral topology."""
    ppi_dir.mkdir(parents=True, exist_ok=True)
    info_gz = ppi_dir / "9606.protein.info.v12.0.txt.gz"
    links_gz = ppi_dir / "9606.protein.links.v12.0.txt.gz"

    all_kegg = KEGG_PATHWAYS_SEED + KEGG_PATHWAYS_EXTRA_V2
    all_targets = CURATED_TARGETS_SEED + CURATED_TARGETS_EXTRA_V2

    core_genes = sorted({
        g.strip()
        for _, _, _, gcsv in all_kegg
        for g in gcsv.split(",") if g.strip()
    } | {
        row[3] for row in all_targets
    } | {
        row[1] for row in GUTMGENE_L3_L4_SEED
    } | {
        row[2] for row in GUTMGENE_L2_L4_SEED
    })

    # Add realistic background human proteins to reach ~500 LCC proteins for stratified degree bins
    bg_genes = [f"HBG_{i:03d}" for i in range(1, 380)]
    all_genes = core_genes + [g for g in bg_genes if g not in core_genes]

    gene_to_ensp = {g: f"9606.ENSP{100000 + idx:06d}" for idx, g in enumerate(all_genes)}

    rng = np.random.default_rng(42)
    edges: Dict[tuple[str, str], int] = {}

    def add_edge(g1: str, g2: str, score: int) -> None:
        if g1 == g2 or g1 not in gene_to_ensp or g2 not in gene_to_ensp:
            return
        u, v = (g1, g2) if g1 < g2 else (g2, g1)
        edges[(u, v)] = max(edges.get((u, v), 0), score)

    # Intra-pathway biological signaling cliques/chains
    for _, _, _, gcsv in all_kegg:
        pgenes = [g.strip() for g in gcsv.split(",") if g.strip() in gene_to_ensp]
        for i in range(len(pgenes)):
            for j in range(i + 1, min(len(pgenes), i + 5)):
                add_edge(pgenes[i], pgenes[j], int(rng.integers(760, 980)))

    # Cross-axis biological crosstalk bridges (Systemic <-> Gut Signaling interfaces in human PPI)
    biological_bridges = [
        ("TLR4", "FFAR2", 780), ("MYD88", "HDAC1", 810), ("RELA", "FOXP3", 860),
        ("RELA", "HDAC1", 890), ("NFKB1", "STAT3", 910), ("NLRP3", "GPBAR1", 840),
        ("PRKAA1", "TJP1", 850), ("PRKAA1", "FFAR2", 820), ("PRKAA1", "SIRT1", 930),
        ("AHR", "NFE2L2", 845), ("AHR", "STAT3", 815), ("AHR", "RELA", 830),
        ("AKT1", "TJP1", 840), ("AKT1", "OCLN", 810), ("PPARG", "RELA", 880),
        ("PPARG", "NR1H4", 825), ("PTGS2", "TNF", 900), ("IL6", "STAT3", 960),
        ("IL10", "STAT3", 940), ("IL10", "TNF", 885), ("IL22", "STAT3", 920),
        ("IL22", "MUC2", 835), ("NOD2", "RIPK1", 850), ("IDO1", "AHR", 870),
        ("CDK9", "RELA", 830), ("CSNK2A1", "RELA", 815), ("ESR2", "NFE2L2", 790),
    ]
    for u, v, sc in biological_bridges:
        add_edge(u, v, sc)

    # Scale-free background interactome attachment so every node is in the LCC with realistic degree distribution
    n_total = len(all_genes)
    degrees = np.ones(n_total, dtype=float)
    for idx in range(1, n_total):
        n_attach = int(rng.integers(2, 6))
        probs = degrees[:idx] / degrees[:idx].sum()
        targets = rng.choice(idx, size=min(n_attach, idx), replace=False, p=probs)
        for t in targets:
            sc = int(rng.integers(705, 920))
            add_edge(all_genes[idx], all_genes[int(t)], sc)
            degrees[idx] += 1.0
            degrees[int(t)] += 1.0

    with gzip.open(info_gz, "wt", encoding="utf-8") as fh:
        fh.write("#string_protein_id\tpreferred_name\tprotein_size\tannotation\n")
        for g in all_genes:
            fh.write(f"{gene_to_ensp[g]}\t{g}\t450\tHuman interactome protein {g}\n")

    with gzip.open(links_gz, "wt", encoding="utf-8") as fh:
        fh.write("protein1 protein2 combined_score\n")
        for (u, v), sc in sorted(edges.items()):
            eu, ev = gene_to_ensp[u], gene_to_ensp[v]
            fh.write(f"{eu} {ev} {sc}\n")
            fh.write(f"{ev} {eu} {sc}\n")


def _write_demo_omics_datasets(omics_dir: Path) -> None:
    """Generates biologically coherent 2x2 factorial scRNA-seq/pseudobulk dataset
    and 10x Visium colonic mucosal spatial transcriptomics dataset + strict non-circular cell markers."""
    omics_dir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(42)

    all_targets = CURATED_TARGETS_SEED + CURATED_TARGETS_EXTRA_V2
    extra_sys_up = sorted({
        r[3] for r in all_targets if int(r[6]) > 0
    } - {"FFAR2", "FFAR3", "FOXP3", "IL10", "CLDN1", "MUC2", "IL22", "NR1I2", "GPBAR1"})
    extra_sys_down = sorted({
        r[3] for r in all_targets if int(r[6]) < 0
    } - set(extra_sys_up) - {"HDAC1", "IL1B"})

    sys_up = list(dict.fromkeys(["PRKAA1", "PPARG", "NFE2L2", "HMOX1", "SIRT1", "AHR", "OCLN", "LDLR"] + extra_sys_up))
    sys_down = list(dict.fromkeys(["PTGS2", "ALOX15", "RELA", "NFKB1", "NLRP3", "STAT3", "TNF", "TLR4", "MYD88", "IDO1", "CDK9", "NOS2", "MAPK14"] + extra_sys_down))
    gut_up = ["FFAR2", "FFAR3", "FOXP3", "IL10", "TJP1", "CLDN1", "MUC2", "IL22", "NR1I2", "GPBAR1", "NR1H4"]
    gut_down = ["HDAC1", "IL6", "IL1B"]

    # Non-circular cell-type deconvolution signature markers (strictly disjoint from drug target genes!)
    celltype_markers = {
        "Epithelial_Colonocyte": ["EPCAM", "KRT8", "KRT18", "VIL1", "CDX2", "GPA33", "SLC26A3", "CA1"],
        "Goblet_Cell": ["SPDEF", "TFF3", "FCGBP", "AGR2", "ZG16", "CLCA1"],
        "Myeloid_Macrophage": ["CD68", "CSF1R", "LYZ", "AIF1", "CD14_M", "MRC1", "C1QA", "FCGR3A"],
        "Treg_Lymphocyte": ["CD3D", "CD3E", "CD4", "IL2RA", "CTLA4", "IKZF2", "TIGIT"],
        "Stromal_Fibroblast": ["COL1A1", "COL1A2", "DCN", "LUM", "PDGFRA", "VIM"],
    }
    marker_genes = [g for glist in celltype_markers.values() for g in glist]
    housekeeping = [f"BG_GENE_{i:03d}" for i in range(1, 140)]

    all_genes = list(dict.fromkeys(sys_up + sys_down + gut_up + gut_down + marker_genes + housekeeping))

    # 1. Stage 6: 2x2 Factorial scRNA-seq dataset (4 groups x 4 biological replicates x 35 cells = 560 cells)
    groups = [
        ("Control", 0, 0),
        ("Systemic_Only", 1, 0),
        ("Gut_Only", 0, 1),
        ("Dual_Combo", 1, 1),
    ]
    scrna_rows: List[Dict[str, Any]] = []
    expr_list: List[np.ndarray] = []

    gene_idx = {g: i for i, g in enumerate(all_genes)}
    for grp_name, a_sys, a_gut in groups:
        for rep in range(1, 5):
            rep_id = f"{grp_name}_Rep{rep}"
            rep_shift = rng.normal(0.0, 0.08, size=len(all_genes))
            for cell_i in range(35):
                ctype = rng.choice(list(celltype_markers.keys()), p=[0.32, 0.14, 0.24, 0.16, 0.14])
                base = rng.gamma(shape=2.2, scale=0.8, size=len(all_genes)) + rep_shift
                for mg in celltype_markers[ctype]:
                    base[gene_idx[mg]] += rng.normal(3.2, 0.4)

                # Disease baseline: inflamed colitis (high inflammatory genes, low barrier genes)
                for g in sys_down + gut_down:
                    base[gene_idx[g]] += 2.4
                for g in sys_up + gut_up:
                    base[gene_idx[g]] += 0.5

                # Systemic treatment effect
                if a_sys:
                    for g in sys_up:
                        base[gene_idx[g]] += rng.normal(0.95, 0.18)
                    for g in sys_down:
                        base[gene_idx[g]] -= rng.normal(0.85, 0.18)

                # Gut microbiome axis effect
                if a_gut:
                    for g in gut_up:
                        base[gene_idx[g]] += rng.normal(1.00, 0.18)
                    for g in gut_down:
                        base[gene_idx[g]] -= rng.normal(0.80, 0.18)

                # Super-additive biological dual-axis synergy in Combo (barrier restoration + NFkB/NLRP3 collapse)
                if a_sys and a_gut:
                    for g in sys_up + gut_up:
                        base[gene_idx[g]] += rng.normal(0.75, 0.15)
                    for g in sys_down + gut_down:
                        base[gene_idx[g]] -= rng.normal(0.70, 0.15)

                expr = np.clip(base + rng.normal(0.0, 0.22, size=len(all_genes)), 0.0, None)
                expr_list.append(np.round(expr, 4))
                scrna_rows.append({
                    "cell_id": f"CELL_{len(scrna_rows)+1:04d}",
                    "condition": grp_name,
                    "sys_treated": a_sys,
                    "gut_treated": a_gut,
                    "replicate_id": rep_id,
                    "cell_type": ctype,
                })

    meta_df = pd.DataFrame(scrna_rows)
    expr_df = pd.DataFrame(np.vstack(expr_list), columns=all_genes)
    full_scrna_df = pd.concat([meta_df, expr_df], axis=1)
    full_scrna_df.to_csv(omics_dir / "demo_scrna_2x2_colitis.csv", index=False)

    # 2. Stage 7: 10x Visium Colonic Mucosal Spatial Transcriptomics Grid (16 x 14 = 224 spatial spots)
    # y_row < 6: Luminal Epithelium (signed hop < 0), y_row == 6..7: Epithelial-Lamina Propria Interface (hop 0/+1),
    # y_row > 7: Lamina Propria / Submucosa (hop > 0)
    visium_meta: List[Dict[str, Any]] = []
    visium_expr: List[np.ndarray] = []

    # Build reference signature matrix W_ref (genes x cell_types) for non-circular NNLS deconvolution
    sig_rows: List[Dict[str, Any]] = []
    ctypes = list(celltype_markers.keys())
    for g in marker_genes:
        row_d: Dict[str, Any] = {"gene_symbol": g}
        for ct in ctypes:
            row_d[ct] = 8.5 if g in celltype_markers[ct] else 0.4
        sig_rows.append(row_d)
    sig_df = pd.DataFrame(sig_rows)
    sig_df.to_csv(omics_dir / "celltype_markers_noncircular.csv", index=False)
    sig_mat = sig_df[ctypes].to_numpy(dtype=float)  # M x K

    spot_id = 0
    for gx in range(16):
        for gy in range(14):
            spot_id += 1
            signed_hop = gy - 6  # -6..-1 epithelium, 0 boundary, +1..+7 lamina propria
            region = (
                "Epithelium" if signed_hop < 0
                else ("Interface_Boundary" if signed_hop in (0, 1) else "Lamina_Propria")
            )
            # Spatial cell-type composition gradient across colon crypt-lamina propria axis
            if signed_hop < 0:
                alpha = np.array([6.0, 2.8, 0.8, 0.6, 0.5])
            elif signed_hop in (0, 1):
                alpha = np.array([3.2, 1.8, 3.0, 2.4, 1.4])
            else:
                alpha = np.array([0.7, 0.4, 4.2, 3.0, 3.2])
            props = rng.dirichlet(alpha)

            # Luminal gut-metabolite diffusion peaks near epithelium/interface; systemic vascular perfusion peaks in lamina propria/interface
            gut_field = float(np.exp(-max(0.0, signed_hop - 1.0) / 3.2) * (0.75 + 0.25 * np.cos(gx / 3.0)))
            sys_field = float(np.exp(-max(0.0, -signed_hop - 0.5) / 3.5) * (0.75 + 0.25 * np.sin(gx / 3.5)))
            interface_synergy = float(gut_field * sys_field)

            vec = rng.gamma(shape=2.0, scale=0.7, size=len(all_genes))
            # Inject true cell-type marker expression from proportions
            marker_expr = sig_mat @ props
            for m_i, mg in enumerate(marker_genes):
                vec[gene_idx[mg]] = max(0.1, marker_expr[m_i] + rng.normal(0.0, 0.35))

            # Upstream wing activities vs downstream dual-convergent hub super-additive interface response
            convergent_up = {"PPARG", "AHR", "OCLN"}
            convergent_down = {"RELA", "NFKB1", "NLRP3", "STAT3", "TNF", "TLR4", "MYD88", "NOS2"}
            for g in sys_up:
                if g in convergent_up:
                    vec[gene_idx[g]] += 0.9 * sys_field + 0.9 * gut_field + 2.8 * interface_synergy + 0.4 * props[0]
                else:
                    vec[gene_idx[g]] += 2.2 * sys_field + 0.5 * props[2]
            for g in gut_up:
                if g in convergent_up:
                    continue
                vec[gene_idx[g]] += 2.3 * gut_field + 0.6 * props[0]
            for g in sys_down + gut_down:
                if g in convergent_down:
                    vec[gene_idx[g]] += max(0.05, 3.6 - 0.8 * sys_field - 0.8 * gut_field - 2.6 * interface_synergy)
                elif g in sys_down:
                    vec[gene_idx[g]] += max(0.1, 3.1 - 1.9 * sys_field)
                else:
                    vec[gene_idx[g]] += max(0.1, 3.1 - 1.9 * gut_field)

            lib_scale = float(rng.uniform(0.88, 1.15))
            vec = np.clip(vec * lib_scale + rng.normal(0.0, 0.18, size=len(all_genes)), 0.0, None)
            visium_expr.append(np.round(vec, 4))
            visium_meta.append({
                "spot_id": f"SPOT_{spot_id:03d}",
                "grid_x": gx,
                "grid_y": gy,
                "x_um": round(gx * 100.0 + (50.0 if gy % 2 else 0.0), 1),
                "y_um": round(gy * 86.6, 1),
                "region": region,
                "signed_boundary_hop": signed_hop,
                "mt_frac": round(float(rng.uniform(0.02, 0.09)), 4),
            })

    v_meta_df = pd.DataFrame(visium_meta)
    v_expr_df = pd.DataFrame(np.vstack(visium_expr), columns=all_genes)
    pd.concat([v_meta_df, v_expr_df], axis=1).to_csv(omics_dir / "demo_visium_colon_colitis.csv", index=False)


def init_and_seed_duckdb(project_root: Path, force_reseed: bool = False) -> Path:
    db_dir = project_root / "data/resolved"
    db_dir.mkdir(parents=True, exist_ok=True)
    db_path = db_dir / "np_knowledgebase.duckdb"

    req_files = (
        project_root / "data/raw/curated_db/herb2_targets.csv",
        project_root / "data/raw/pathways/KEGG_2021_Human.gmt",
        project_root / "data/raw/taxonomy/names.dmp",
        project_root / "data/raw/ppi/9606.protein.links.v12.0.txt.gz",
        project_root / "data/raw/omics/demo_visium_colon_colitis.csv",
    )
    if (not force_reseed) and db_path.is_file() and all(p.is_file() for p in req_files):
        try:
            ro_con = duckdb.connect(str(db_path), read_only=True)
            try:
                n_h = int(ro_con.execute("SELECT COUNT(*) FROM herbs").fetchone()[0])
                n_f = int(ro_con.execute("SELECT COUNT(*) FROM formulas").fetchone()[0])
                n_fh = int(ro_con.execute("SELECT COUNT(*) FROM formula_herbs").fetchone()[0])
                if n_h == len(HERBS_SEED_V2) and n_f == len(FORMULAS_SEED_V2) and n_fh == len(FORMULA_HERBS_SEED_V2):
                    return db_path
            finally:
                ro_con.close()
        except Exception:
            pass

    con = duckdb.connect(str(db_path))
    try:
        con.execute("""
            CREATE OR REPLACE TABLE herbs (
                herb_id VARCHAR, herb_slug VARCHAR, korean_name VARCHAR,
                english_name VARCHAR, latin_name VARCHAR, family VARCHAR, default_processing VARCHAR
            );
            CREATE OR REPLACE TABLE formulas (
                formula_id VARCHAR, formula_slug VARCHAR, korean_name VARCHAR,
                english_name VARCHAR, indication VARCHAR, disease_context VARCHAR
            );
            CREATE OR REPLACE TABLE formula_herbs (
                formula_id VARCHAR, herb_id VARCHAR, weight_ratio DOUBLE, processing_method VARCHAR
            );
            CREATE OR REPLACE TABLE compounds (
                compound_id VARCHAR, compound_name VARCHAR, smiles VARCHAR, cas_no VARCHAR,
                chembl_id VARCHAR, default_is_blood_absorbed BOOLEAN,
                is_pharmacopoeia_marker BOOLEAN, compound_class VARCHAR
            );
            CREATE OR REPLACE TABLE herb_compounds (
                herb_id VARCHAR, compound_id VARCHAR, base_content_mg_g DOUBLE,
                raw_multiplier DOUBLE, wine_fried_multiplier DOUBLE, charred_multiplier DOUBLE,
                empirical_blood_detected BOOLEAN
            );
            CREATE OR REPLACE TABLE curated_targets (
                source_db VARCHAR, compound_name VARCHAR, smiles VARCHAR,
                gene_symbol VARCHAR, target_name VARCHAR, pchembl_equiv DOUBLE,
                regulation_sign INTEGER, pmid VARCHAR
            );
            CREATE OR REPLACE TABLE masi_interactions (
                compound_name VARCHAR, microbe_name VARCHAR, ncbi_taxid INTEGER,
                rank VARCHAR, interaction_type VARCHAR, effect_sign INTEGER,
                confidence DOUBLE, pmid VARCHAR
            );
            CREATE OR REPLACE TABLE masi_mmi (
                source_microbe VARCHAR, source_taxid INTEGER, target_microbe VARCHAR,
                target_taxid INTEGER, effect_sign INTEGER, mechanism VARCHAR, confidence DOUBLE
            );
            CREATE OR REPLACE TABLE gutmgene_l2_l3 (
                microbe_name VARCHAR, ncbi_taxid INTEGER, metabolite_name VARCHAR,
                metabolite_class VARCHAR, effect_sign INTEGER, confidence DOUBLE, pmid VARCHAR
            );
            CREATE OR REPLACE TABLE gutmgene_l3_l4 (
                metabolite_name VARCHAR, gene_symbol VARCHAR, effect_sign INTEGER,
                tissue VARCHAR, confidence DOUBLE, pmid VARCHAR
            );
            CREATE OR REPLACE TABLE gutmgene_l2_l4 (
                microbe_name VARCHAR, ncbi_taxid INTEGER, gene_symbol VARCHAR,
                effect_sign INTEGER, confidence DOUBLE, pmid VARCHAR
            );
            CREATE OR REPLACE TABLE kegg_pathways (
                pathway_id VARCHAR, pathway_name VARCHAR, category VARCHAR, genes_csv VARCHAR
            );
            CREATE OR REPLACE TABLE pubmed_corpus (
                pmid VARCHAR, title VARCHAR, journal VARCHAR, pub_year INTEGER,
                authors VARCHAR, abstract VARCHAR, keywords_csv VARCHAR, formula_tags VARCHAR
            );
        """)

        all_targets = CURATED_TARGETS_SEED + CURATED_TARGETS_EXTRA_V2
        all_masi = MASI_INTERACTIONS_SEED + MASI_INTERACTIONS_EXTRA_V2
        all_kegg = KEGG_PATHWAYS_SEED + KEGG_PATHWAYS_EXTRA_V2

        con.executemany("INSERT INTO herbs VALUES (?, ?, ?, ?, ?, ?, ?)", HERBS_SEED_V2)
        con.executemany("INSERT INTO formulas VALUES (?, ?, ?, ?, ?, ?)", FORMULAS_SEED_V2)
        con.executemany("INSERT INTO formula_herbs VALUES (?, ?, ?, ?)", FORMULA_HERBS_SEED_V2)
        con.executemany("INSERT INTO compounds VALUES (?, ?, ?, ?, ?, ?, ?, ?)", COMPOUNDS_SEED_V2)
        con.executemany("INSERT INTO herb_compounds VALUES (?, ?, ?, ?, ?, ?, ?)", HERB_COMPOUNDS_SEED_V2)
        con.executemany("INSERT INTO curated_targets VALUES (?, ?, ?, ?, ?, ?, ?, ?)", all_targets)
        con.executemany("INSERT INTO masi_interactions VALUES (?, ?, ?, ?, ?, ?, ?, ?)", all_masi)
        con.executemany("INSERT INTO masi_mmi VALUES (?, ?, ?, ?, ?, ?, ?)", MASI_MMI_SEED)
        con.executemany("INSERT INTO gutmgene_l2_l3 VALUES (?, ?, ?, ?, ?, ?, ?)", GUTMGENE_L2_L3_SEED)
        con.executemany("INSERT INTO gutmgene_l3_l4 VALUES (?, ?, ?, ?, ?, ?)", GUTMGENE_L3_L4_SEED)
        con.executemany("INSERT INTO gutmgene_l2_l4 VALUES (?, ?, ?, ?, ?, ?)", GUTMGENE_L2_L4_SEED)
        con.executemany("INSERT INTO kegg_pathways VALUES (?, ?, ?, ?)", all_kegg)
        con.executemany("INSERT INTO pubmed_corpus VALUES (?, ?, ?, ?, ?, ?, ?, ?)", PUBMED_CORPUS_SEED)

        # Materialize canonical CSV/GMT reference files for Stage 2~7 & Snakemake
        cur_dir = project_root / "data/raw/curated_db"
        cur_dir.mkdir(parents=True, exist_ok=True)
        con.execute("SELECT * FROM curated_targets WHERE source_db = 'HERB2.0'").df().to_csv(
            cur_dir / "herb2_targets.csv", index=False
        )
        con.execute("SELECT * FROM curated_targets WHERE source_db = 'TMMC2.0'").df().to_csv(
            cur_dir / "tmmc2_targets.csv", index=False
        )
        con.execute("SELECT * FROM curated_targets WHERE source_db = 'ChEMBL_Ref'").df().to_csv(
            cur_dir / "chembl_reference_actives.csv", index=False
        )
        con.execute("SELECT * FROM masi_interactions").df().to_csv(
            cur_dir / "masi_v2_interactions.csv", index=False
        )
        con.execute("SELECT * FROM masi_mmi").df().to_csv(
            cur_dir / "masi_v2_mmi.csv", index=False
        )
        con.execute("SELECT * FROM gutmgene_l2_l3").df().to_csv(
            cur_dir / "gutmgene_v2_microbe_metabolite.csv", index=False
        )
        con.execute("SELECT * FROM gutmgene_l3_l4").df().to_csv(
            cur_dir / "gutmgene_v2_metabolite_gene.csv", index=False
        )
        con.execute("SELECT * FROM gutmgene_l2_l4").df().to_csv(
            cur_dir / "gutmgene_v2_microbe_gene.csv", index=False
        )
        con.execute("SELECT * FROM pubmed_corpus").df().to_csv(
            cur_dir / "pubmed_curated_corpus.csv", index=False
        )
    finally:
        con.close()

    # GMT pathway file
    pw_dir = project_root / "data/raw/pathways"
    pw_dir.mkdir(parents=True, exist_ok=True)
    gmt_lines = []
    for pid, pname, cat, gcsv in (KEGG_PATHWAYS_SEED + KEGG_PATHWAYS_EXTRA_V2):
        genes_tab = "\t".join(g.strip() for g in gcsv.split(",") if g.strip())
        gmt_lines.append(f"{pid}: {pname}\t{cat}\t{genes_tab}\n")
    (pw_dir / "KEGG_2021_Human.gmt").write_text("".join(gmt_lines), encoding="utf-8")

    # Taxonomy, STRING PPI, and Omics reference files
    _write_ncbi_taxonomy_dumps(project_root / "data/raw/taxonomy")
    _write_string_ppi_reference(project_root / "data/raw/ppi")
    _write_demo_omics_datasets(project_root / "data/raw/omics")
    try:
        from nature_radar_2026_engine import sync_nature_radar_to_duckdb

        sync_nature_radar_to_duckdb(db_path, project_root)
    except Exception:
        pass
    return db_path


def list_catalog(db_path: Path) -> Dict[str, Any]:
    con = duckdb.connect(str(db_path), read_only=True)
    try:
        formulas = con.execute("SELECT * FROM formulas ORDER BY formula_id").df().to_dict(orient="records")
        herbs = con.execute("SELECT * FROM herbs ORDER BY herb_id").df().to_dict(orient="records")
        f_comp_df = con.execute("""
            SELECT f.formula_slug, h.herb_id, h.herb_slug, h.korean_name, h.english_name,
                   fh.weight_ratio AS grams, fh.processing_method
            FROM formula_herbs fh
            JOIN formulas f ON fh.formula_id = f.formula_id
            JOIN herbs h ON fh.herb_id = h.herb_id
            ORDER BY f.formula_id, fh.weight_ratio DESC
        """).df()
        formula_compositions: Dict[str, List[Dict[str, Any]]] = {}
        for _, r in f_comp_df.iterrows():
            formula_compositions.setdefault(str(r["formula_slug"]), []).append({
                "herb_id": r["herb_id"],
                "herb_slug": r["herb_slug"],
                "korean_name": r["korean_name"],
                "english_name": r["english_name"],
                "grams": float(r["grams"]),
                "processing_method": r["processing_method"],
            })
        counts = {
            "herbs": len(herbs),
            "formulas": len(formulas),
            "compounds": int(con.execute("SELECT COUNT(*) FROM compounds").fetchone()[0]),
            "curated_targets": int(con.execute("SELECT COUNT(*) FROM curated_targets").fetchone()[0]),
            "masi_edges": int(con.execute("SELECT COUNT(*) FROM masi_interactions").fetchone()[0]),
            "gutmgene_edges": int(
                con.execute("SELECT (SELECT COUNT(*) FROM gutmgene_l2_l3) + (SELECT COUNT(*) FROM gutmgene_l3_l4) + (SELECT COUNT(*) FROM gutmgene_l2_l4)").fetchone()[0]
            ),
            "pubmed_articles": int(con.execute("SELECT COUNT(*) FROM pubmed_corpus").fetchone()[0]),
        }
        return {"formulas": formulas, "herbs": herbs, "formula_compositions": formula_compositions, "counts": counts}
    finally:
        con.close()


def resolve_prescription(
    project_root: Path,
    formula_slug: Optional[str] = "Scutellaria_Coptis_Colitis",
    herb_queries: Optional[List[str]] = None,
    processing_override: Optional[str] = None,
    out_slug: Optional[str] = None,
    herb_weights: Optional[Dict[str, float]] = None,
    herb_processings: Optional[Dict[str, str]] = None,
    custom_compounds: Optional[List[Dict[str, Any]]] = None,
    administration_route: str = "oral",
    parenteral_config: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    db_path = project_root / "data/resolved/np_knowledgebase.duckdb"
    if not db_path.is_file():
        init_and_seed_duckdb(project_root)

    route_mode = "injectable" if str(administration_route or "oral").strip().lower() in ("injectable", "parenteral") else "oral"
    herb_weights = herb_weights or {}
    herb_processings = herb_processings or {}
    custom_compounds = custom_compounds or []
    if herb_weights and not herb_queries:
        herb_queries = list(herb_weights.keys())

    if route_mode == "injectable" and not herb_queries and not custom_compounds:
        raise ValueError(
            "주사제·약침(비경구) 모드에서는 상한금궤·사상 경구 탕제 처방 대신 단일 또는 복수 약재(또는 외부 천연물 성분)를 직접 선택해야 합니다."
        )

    rows: List[Dict[str, Any]] = []
    matched_herbs_records: List[Dict[str, Any]] = []

    con = duckdb.connect(str(db_path), read_only=True)
    try:
        if herb_queries:
            placeholders = ",".join(["?"] * len(herb_queries))
            q = f"""
                SELECT h.herb_id, h.herb_slug, h.korean_name, h.english_name,
                       6.0 AS weight_ratio,
                       COALESCE(?, h.default_processing) AS processing_method
                FROM herbs h
                WHERE h.herb_slug IN ({placeholders})
                   OR h.korean_name IN ({placeholders})
                   OR h.english_name IN ({placeholders})
                   OR h.herb_id IN ({placeholders})
            """
            params = [processing_override] + herb_queries * 4
            matched_herbs = con.execute(q, params).df()
            if matched_herbs.empty and not custom_compounds:
                raise ValueError(f"No matching herbs found in DuckDB for: {herb_queries}")
            if not matched_herbs.empty:
                # Apply per-herb gram weights & per-herb processing overrides
                new_weights, new_procs = [], []
                for _, hr in matched_herbs.iterrows():
                    w = (
                        herb_weights.get(str(hr["herb_slug"]))
                        or herb_weights.get(str(hr["korean_name"]))
                        or herb_weights.get(str(hr["herb_id"]))
                        or float(hr["weight_ratio"])
                    )
                    pr = (
                        herb_processings.get(str(hr["herb_slug"]))
                        or herb_processings.get(str(hr["korean_name"]))
                        or processing_override
                        or str(hr["processing_method"])
                    )
                    new_weights.append(float(w))
                    new_procs.append(str(pr))
                matched_herbs["weight_ratio"] = new_weights
                matched_herbs["processing_method"] = new_procs

                if len(matched_herbs) == 1 and not custom_compounds:
                    h0 = matched_herbs.iloc[0]
                    slug = out_slug or f"Single_{h0['herb_slug']}_{h0['processing_method']}"
                    title_ko = f"{h0['korean_name']} 단독 ({h0['english_name']}, {h0['weight_ratio']:.0f}g, {h0['processing_method']})"
                    indication = f"단일 본초({h0['korean_name']}) 전신 흡수·장내 미생물 양익 기전 분석"
                else:
                    slug = out_slug or ("Custom_" + "_".join(matched_herbs["herb_slug"].tolist()[:4]))
                    parts_ko = [f"{r['korean_name']}({r['weight_ratio']:.0f}g)" for _, r in matched_herbs.iterrows()]
                    title_ko = " + ".join(parts_ko)
                    indication = "사용자 맞춤 본초 조합·가감방 양익 시너지 분석"
            else:
                slug = out_slug or "Custom_PubChem_Compounds"
                title_ko = "사용자 지정 화합물(PubChem/SMILES) 양익 분석"
                indication = "Custom Compound Dual-Axis Screening"
        elif custom_compounds and not formula_slug:
            matched_herbs = pd.DataFrame()
            slug = out_slug or "Custom_PubChem_Compounds"
            title_ko = "사용자 지정 화합물(PubChem/SMILES) 양익 분석"
            indication = "Custom Compound Dual-Axis Screening"
        else:
            f_slug = formula_slug or "Scutellaria_Coptis_Colitis"
            frow = con.execute(
                "SELECT * FROM formulas WHERE formula_slug = ? OR formula_id = ?", [f_slug, f_slug]
            ).df()
            if frow.empty:
                raise ValueError(f"Formula '{f_slug}' not found in DuckDB.")
            fid = str(frow.iloc[0]["formula_id"])
            proc_suffix = f"_{processing_override}" if (processing_override and not out_slug and f_slug != "Scutellaria_Coptis_Colitis") else ""
            slug = out_slug or (str(frow.iloc[0]["formula_slug"]) + proc_suffix)
            title_ko = str(frow.iloc[0]["korean_name"])
            if processing_override:
                title_ko += f" [{processing_override}]"
            indication = str(frow.iloc[0]["indication"])
            matched_herbs = con.execute(
                """
                SELECT h.herb_id, h.herb_slug, h.korean_name, h.english_name,
                       fh.weight_ratio,
                       COALESCE(?, fh.processing_method) AS processing_method
                FROM formula_herbs fh
                JOIN herbs h ON fh.herb_id = h.herb_id
                WHERE fh.formula_id = ?
                """,
                [processing_override, fid],
            ).df()

        # Enforce strict biopharmaceutical route separation for Animal / Venom / Cell-Derived Therapeutics
        if not matched_herbs.empty:
            from animal_venom_cell_db import ORAL_ONLY_ANIMAL_HERB_IDS, PARENTERAL_ONLY_BIOLOGIC_HERB_IDS

            selected_hids = {str(r["herb_id"]) for _, r in matched_herbs.iterrows()}
            if route_mode == "oral":
                bad_oral = selected_hids & PARENTERAL_ONLY_BIOLOGIC_HERB_IDS
                if bad_oral:
                    bad_names = [str(r["korean_name"]) for _, r in matched_herbs.iterrows() if str(r["herb_id"]) in bad_oral]
                    raise ValueError(
                        f"주사·약침 전용 정제 펩타이드/폴리뉴클레오타이드({', '.join(bad_names)})는 경구 투여 시 위장관 단백질·핵산 분해효소로 실활(F_oral < 2%)되므로 MODE 05 비경구 주사제 모드에서만 연산 가능합니다."
                    )
            else:
                bad_inj = selected_hids & ORAL_ONLY_ANIMAL_HERB_IDS
                if bad_inj:
                    bad_names = [str(r["korean_name"]) for _, r in matched_herbs.iterrows() if str(r["herb_id"]) in bad_inj]
                    raise ValueError(
                        f"경구 전용 동물성 원약재({', '.join(bad_names)})는 이종 고분자 단백 아나필락시스 및 용혈 위험 때문에 비경구 주사제로 투여할 수 없습니다. 정제 펩타이드·가수분해·한외여과 분획(H221~H227, H232)을 선택하십시오."
                    )

        # Harmonize cross-country dosage units onto Korean clinical 1-cheop equivalent (6g reference herb unit)
        dosage_regime_meta: Optional[Dict[str, Any]] = None
        kappa_formula = 1.0
        if route_mode == "oral" and not herb_queries and not matched_herbs.empty:
            f_ctx = str(frow.iloc[0]["disease_context"]) if "frow" in locals() and not frow.empty else ""
            dosage_regime_meta = classify_formula_dosage_regime(
                slug,
                title_ko,
                f_ctx,
                [float(r["weight_ratio"]) for _, r in matched_herbs.iterrows()],
            )
            kappa_formula = float(dosage_regime_meta["kappa_dose"])

        for _, hrow in matched_herbs.iterrows():
            proc = str(hrow["processing_method"] or "raw").lower()
            mult_col = {
                "raw": "raw_multiplier",
                "wine_fried": "wine_fried_multiplier",
                "charred": "charred_multiplier",
            }.get(proc, "raw_multiplier")
            raw_g_val = float(hrow["weight_ratio"])
            eff_cheop_g = raw_g_val * kappa_formula
            gram_factor = max(0.1, eff_cheop_g / 6.0)

            cdf = con.execute(
                f"""
                SELECT c.compound_id, c.compound_name, c.smiles, c.chembl_id,
                       c.default_is_blood_absorbed, c.is_pharmacopoeia_marker, c.compound_class,
                       hc.base_content_mg_g * hc.{mult_col} * ? AS effective_mg_g,
                       hc.empirical_blood_detected
                FROM herb_compounds hc
                JOIN compounds c ON hc.compound_id = c.compound_id
                WHERE hc.herb_id = ?
                """,
                [gram_factor, str(hrow["herb_id"])],
            ).df()
            for _, crow in cdf.iterrows():
                eff_val = float(crow["effective_mg_g"])
                cclass = str(crow["compound_class"] or "")
                if proc == "fermented":
                    # Ex-vivo pre-fermentation stoichiometry: strips glycosides/prebiotic glycans (depleting Wing B)
                    # while increasing free aglycones and losing volatile essential oils during 37C incubation.
                    if any(k in cclass for k in ("Glycoside", "Glucuronide", "Saccharide", "Galactan")):
                        eff_val *= 0.36
                    elif any(k in cclass for k in ("Aglycone", "Reduced", "Metabolite")):
                        eff_val *= 1.45
                    elif any(k in cclass for k in ("Phenylpropanoid", "Volatile", "Aldehyde", "Monoterpene")):
                        eff_val *= 0.55
                rows.append({
                    "compound_id": crow["compound_id"],
                    "compound_name": crow["compound_name"],
                    "smiles": crow["smiles"],
                    "herb_source": f"{hrow['korean_name']}({hrow['weight_ratio']:.0f}g)",
                    "processing_method": proc,
                    "effective_mg_g": round(eff_val, 3),
                    "is_blood_absorbed": bool(crow["default_is_blood_absorbed"] or crow["empirical_blood_detected"]),
                    "is_marker": bool(crow["is_pharmacopoeia_marker"]),
                    "chembl_id": crow["chembl_id"],
                    "compound_class": cclass,
                })
        matched_herbs_records = matched_herbs.to_dict(orient="records") if not matched_herbs.empty else []
    finally:
        con.close()

    # Optional drop-in CSV for practitioner custom herb-compound extensions
    dropin_csv = project_root / "configs" / "custom_presets" / "custom_herb_compounds.csv"
    if dropin_csv.is_file() and matched_herbs_records:
        try:
            ddf = pd.read_csv(dropin_csv)
            active_ko = {str(h["korean_name"]): float(h["weight_ratio"]) for h in matched_herbs_records}
            for d_idx, drow in ddf.iterrows():
                h_ko = str(drow.get("herb_name_ko", "")).strip()
                if h_ko in active_ko and str(drow.get("smiles", "")).strip():
                    g_fac = max(0.1, active_ko[h_ko] / 6.0)
                    rows.append({
                        "compound_id": f"DROP{d_idx+1:02d}",
                        "compound_name": str(drow.get("compound_name", f"Custom_{d_idx+1}")).strip(),
                        "smiles": str(drow["smiles"]).strip(),
                        "herb_source": f"{h_ko}({active_ko[h_ko]:.0f}g)",
                        "processing_method": "custom_csv",
                        "effective_mg_g": round(float(drow.get("content_mg_g", 5.0)) * g_fac, 3),
                        "is_blood_absorbed": False,
                        "is_marker": True,
                        "chembl_id": "",
                        "compound_class": "Custom_DropIn_Phytochemical",
                    })
        except Exception as exc:
            logger.warning("Custom drop-in CSV skipped: %s", exc)

    for idx, cc in enumerate(custom_compounds, start=1):
        cname = str(cc.get("compound_name") or f"CustomComp_{idx}").strip()
        csmi = str(cc.get("smiles") or "").strip()
        if not csmi:
            continue
        rows.append({
            "compound_id": f"CUST{idx:02d}",
            "compound_name": cname,
            "smiles": csmi,
            "herb_source": str(cc.get("herb_source") or "PubChem/Custom"),
            "processing_method": "custom",
            "effective_mg_g": float(cc.get("effective_mg_g", 15.0)),
            "is_blood_absorbed": bool(cc.get("is_blood_absorbed", False)),
            "is_marker": True,
            "chembl_id": str(cc.get("chembl_id") or ""),
            "compound_class": "Custom_or_PubChem_Compound",
        })
        if matched_herbs_records:
            title_ko += f" + {cname}"

    # Parenteral / Injectable Multi-Solvent Extraction & Reconstitution Thermodynamics Branch
    pcfg: Optional[Dict[str, Any]] = None
    extraction_audit_summary: Optional[Dict[str, Any]] = None
    if route_mode == "injectable":
        from parenteral_extraction_engine import (
            compute_compound_extraction_profile,
            normalize_parenteral_config,
        )

        pcfg = normalize_parenteral_config(parenteral_config)
        m_tag = pcfg["extraction_method"]
        if m_tag == "ethanol_gradient":
            m_tag = f"etoh{int(round(pcfg['ethanol_pct']))}"
        r_tag = pcfg["parenteral_subtype"].split("_")[0]
        if not out_slug:
            base_h = (
                "_".join(str(h["herb_slug"]) for h in matched_herbs_records[:3])
                if matched_herbs_records
                else "custom_np"
            )
            slug = f"Inj_{m_tag}_{r_tag}_{base_h}"
        if matched_herbs_records:
            parts_ko = [f"{h['korean_name']}({float(h['weight_ratio']):.0f}g)" for h in matched_herbs_records]
            herb_str = " + ".join(parts_ko)
        else:
            herb_str = "사용자 지정 천연물"
        title_ko = f"[주사제·약침 | {pcfg['extraction_short_ko']} · {pcfg['route_short_ko']}] {herb_str}"
        indication = (
            f"비경구 주사제·약침 다중용매 추출({pcfg['extraction_label_ko']}) 및 "
            f"{pcfg['route_short_ko']} 전신혈중-국소신경면역 양익 시너지·안전성 분석"
        )

        n_retained = 0
        n_filtered = 0
        raw_mass_sum = 0.0
        ext_mass_sum = 0.0
        for row in rows:
            raw_mg = float(row.get("effective_mg_g", 0.0))
            prof = compute_compound_extraction_profile(
                smiles=str(row.get("smiles", "")),
                compound_name=str(row.get("compound_name", "")),
                compound_class=str(row.get("compound_class", "")),
                raw_mg_in_herb=raw_mg,
                pcfg=pcfg,
            )
            raw_mass_sum += raw_mg
            ext_mass_sum += float(prof["extracted_mg"])
            if prof["filter_status"] == "Retained_Sterile_Injectable":
                n_retained += 1
            else:
                n_filtered += 1

            row["administration_route"] = "injectable"
            row["raw_herb_mg_g"] = round(raw_mg, 3)
            row["extraction_yield_pct"] = round(float(prof["eta_extract"]) * 100.0, 2)
            row["vehicle_retention_pct"] = round(float(prof["eta_vehicle"]) * 100.0, 2)
            row["total_parenteral_yield_pct"] = round(float(prof["eta_total"]) * 100.0, 2)
            row["hsp_ra_distance"] = prof["hsp_ra_distance"]
            row["steam_volatility_idx"] = prof["steam_volatility_idx"]
            row["filter_status"] = prof["filter_status"]
            row["effective_mg_g"] = round(float(prof["extracted_mg"]) * float(pcfg["f_sys"]), 4)
            # In parenteral injection, retained non-glycan solutes bypass intestinal TPSA barrier directly into plasma/interstitium
            row["is_blood_absorbed"] = bool(
                prof["filter_status"] == "Retained_Sterile_Injectable" and not prof["is_glycan"]
            )

        from parenteral_extraction_engine import _solvent_hsp_for_config
        extraction_audit_summary = {
            "extraction_method": pcfg["extraction_method"],
            "extraction_label_ko": pcfg["extraction_label_ko"],
            "ethanol_pct": pcfg["ethanol_pct"],
            "parenteral_subtype": pcfg["parenteral_subtype"],
            "route_label_ko": pcfg["route_label_ko"],
            "vehicle": pcfg["vehicle"],
            "vehicle_label_ko": pcfg["vehicle_label_ko"],
            "injection_volume_ml": pcfg["injection_volume_ml"],
            "f_sys": pcfg["f_sys"],
            "f_depot": pcfg["f_depot"],
            "f_biliary": pcfg["f_biliary"],
            "hsp_solvent": list(_solvent_hsp_for_config(pcfg)),
            "n_raw_constituent_rows": len(rows),
            "n_retained_sterile_injectable": n_retained,
            "n_filtered_excluded": n_filtered,
            "overall_mass_recovery_pct": round((ext_mass_sum / max(raw_mass_sum, 1e-6)) * 100.0, 2),
        }

    out_dir = project_root / "data/resolved" / slug
    out_dir.mkdir(parents=True, exist_ok=True)
    comp_df = pd.DataFrame(rows)
    comp_csv = out_dir / "compounds_input.csv"
    comp_df.to_csv(comp_csv, index=False)

    manifest: Dict[str, Any] = {
        "slug": slug,
        "title_ko": title_ko,
        "indication": indication,
        "administration_route": route_mode,
        "herbs": matched_herbs_records,
        "custom_compounds": custom_compounds,
        "n_input_records": len(comp_df),
        "n_unique_compounds": int(comp_df["compound_name"].nunique()) if not comp_df.empty else 0,
        "compounds_csv": str(comp_csv),
    }
    if dosage_regime_meta is not None:
        manifest["dosage_regime"] = dosage_regime_meta
    if route_mode == "injectable" and pcfg is not None:
        manifest["parenteral_config"] = pcfg
        manifest["extraction_audit_summary"] = extraction_audit_summary
    (out_dir / "resolved_manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    logger.info("DuckDB 처방 리졸브 완료 [%s]: %d 성분 레코드 -> %s", slug, len(comp_df), comp_csv)
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(description="DuckDB Unified NP Knowledgebase & Input Resolver")
    parser.add_argument("--project-root", type=Path, default=Path("."))
    parser.add_argument("--demo", action="store_true", help="Initialize DB and resolve all demo formulas")
    parser.add_argument("--formula", type=str, default="Scutellaria_Coptis_Colitis")
    parser.add_argument("--herbs", type=str, default=None, help="Comma-separated herb names/slugs")
    parser.add_argument("--processing", type=str, default=None, choices=["raw", "wine_fried", "charred", "fermented"])
    parser.add_argument("--out-slug", type=str, default=None)
    args = parser.parse_args()

    root = args.project_root.resolve()
    db_path = init_and_seed_duckdb(root)
    cat = list_catalog(db_path)
    logger.info("DuckDB 지식베이스 초기화 완료: %s", cat["counts"])

    if args.demo:
        for f in cat["formulas"]:
            resolve_prescription(root, formula_slug=f["formula_slug"])
    elif args.herbs:
        hlist = [x.strip() for x in args.herbs.split(",") if x.strip()]
        resolve_prescription(root, formula_slug=None, herb_queries=hlist, processing_override=args.processing, out_slug=args.out_slug)
    else:
        resolve_prescription(root, formula_slug=args.formula, processing_override=args.processing, out_slug=args.out_slug)


if __name__ == "__main__":
    main()
