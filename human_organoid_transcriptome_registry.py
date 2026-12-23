"""
Human Patient/Donor Organoid & Mucosal Raw-Transcriptome Reference Registry & Routine Harvester
(`human_organoid_transcriptome_registry.py` — v5.1).

Responsibilities:
  1. Maintains a curated + routinely updated reference corpus of peer-reviewed studies
     evaluating herbal formulas, single herbs / essential oils, purified phytochemicals,
     and gut-microbiome-converted natural product metabolites on **human patient-derived
     or healthy donor-derived 3D organoids, paired human patient mucosal biopsies, and
     human mucosal epithelial selectivity cohorts** with publicly deposited raw/processed
     transcriptomic data (`GSE`, `PRJNA`, `SRP`, `CRA`, `HRA`, `E-MTAB`).
  2. Provides a routine live discovery harvester (`refresh_human_organoid_transcriptome_registry`)
     querying NCBI GEO DataSets (`eutils db=gds`) and Europe PMC REST APIs to discover,
     validate, and persist newly published human organoid + natural product raw-transcriptome
     datasets into `data/resolved/human_organoid_live_updates.json` (with graceful offline fallback).
  3. Computes quantitative **Human Organoid Transcriptome Concordance Scores (`HOTCS`)**
     matching active pipeline cohorts (Stages 1–9) AND QTMIG diagnostic prescriptions /
     parenteral candidates (`#tab-zhengsu`) against empirical human organoid DEG signatures,
     organ/mucosal compartments, latent pathophysiological factors (`LPF: ZS01..ZS53`),
     constituent herbs, and phytochemicals.
"""

from __future__ import annotations

import argparse
import json
import logging
import re
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Set, Tuple

logger = logging.getLogger("human_organoid_transcriptome_registry")

CORPUS_REL_PATH = Path("configs/human_organoid_np_transcriptome_corpus.json")
LIVE_UPDATES_REL_PATH = Path("data/resolved/human_organoid_live_updates.json")

MODEL_TIER_LABELS_KO: Dict[str, str] = {
    "human_3d_organoid": "Tier 1 · 인간 환자/건강인 유래 3D 오르가노이드 생데이터",
    "human_patient_mucosal_biopsy": "Tier 1B · 인간 환자 점막 내시경 생검·임상 코호트 생데이터",
    "human_mucosal_epithelial_model": "Tier 2 · 인간 점막 상피·정상세포 선택성 생데이터",
}

MODEL_TIER_WEIGHTS: Dict[str, float] = {
    "human_3d_organoid": 1.00,
    "human_patient_mucosal_biopsy": 0.96,
    "human_mucosal_epithelial_model": 0.86,
}

# Disambiguated routine discovery queries (avoids false positives like "RNA extract")
ROUTINE_NCBI_GDS_QUERIES: List[str] = [
    '"Homo sapiens"[Organism] AND GSE[ETYP] AND ("intestinal organoids" OR "colonic organoids" OR "colonoids" OR "enteroids" OR "gastric organoids" OR "liver organoids" OR "airway organoids" OR "kidney organoids" OR "endometrial organoids" OR "cerebral organoids" OR "cardiac organoids" OR "retinal organoids" OR "patient-derived organoids") AND (decoction OR "herbal medicine" OR "Chinese herbal" OR Kampo OR Qingdai OR "indigo naturalis" OR "Pien Tze Huang" OR "Gegen Qinlian" OR PHY906)',
    '"Homo sapiens"[Organism] AND GSE[ETYP] AND (organoid OR organoids OR colonoid OR enteroid) AND (berberine OR baicalin OR baicalein OR wogonin OR curcumin OR ginsenoside OR astragaloside OR puerarin OR icariin OR triptolide OR celastrol OR artemisinin OR artesunate OR tanshinone OR honokiol OR paeoniflorin OR glycyrrhizin OR cinnamaldehyde OR "urolithin A" OR indirubin)',
    '"Homo sapiens"[Organism] AND GSE[ETYP] AND ("cervical" OR "gastric mucosa" OR "colonic mucosa" OR "bronchial epithelial" OR "endometrial") AND ("cinnamon essential oil" OR cinnamaldehyde OR decoction OR "herbal formula" OR ginsenoside OR berberine OR baicalin)',
]

ROUTINE_EUROPEPMC_QUERIES: List[str] = [
    'TITLE_ABS:(organoid OR organoids OR colonoid OR enteroid) AND TITLE_ABS:(human OR "patient-derived") AND TITLE_ABS:(decoction OR herbal OR berberine OR baicalin OR baicalein OR curcumin OR ginsenoside OR triptolide OR celastrol OR puerarin OR icariin OR honokiol OR Qingdai OR "indigo naturalis" OR "Pien Tze Huang" OR "urolithin A") AND (GSE* OR PRJNA* OR CRA0* OR HRA0* OR "E-MTAB")',
]

GENUINE_NP_KEYWORDS_RE = re.compile(
    r"\b(?:decoction|herbal|kampo|qingdai|indigo\s+naturalis|indirubin|pien\s+tze\s+huang|"
    r"gegen\s+qinlian|phy906|shenbai|zhenqi|jianpi|huiyangjiuji|berberine|baicalin|baicalein|"
    r"wogonin|curcumin|andrographis|andrographolide|ginsenoside|astragaloside|puerarin|icariin|"
    r"triptolide|celastrol|artemisinin|artesunate|tanshinone|honokiol|magnolol|paeoniflorin|"
    r"glycyrrhizin|cinnamaldehyde|cinnamon\s+essential\s+oil|silymarin|silibinin|quercetin|"
    r"resveratrol|urolithin|butyrate|crotonate|lipoic\s+acid|rhein|emodin|matrine|shikonin)\b",
    re.IGNORECASE,
)

ACCESSION_RE = re.compile(r"\b(?:GSE\d{4,7}|PRJNA\d{5,8}|SRP\d{5,8}|CRA\d{5,8}|HRA\d{5,8}|E-MTAB-\d{3,6})\b")


def _normalize_token(s: str) -> str:
    return re.sub(r"[^0-9a-zA-Z가-힣]+", "", str(s or "").strip().lower())


def load_organoid_transcriptome_corpus(project_root: Optional[Path] = None) -> Dict[str, Any]:
    """Loads curated base corpus merged with any persisted routine live-update entries."""
    root = (project_root or Path(__file__).resolve().parent).resolve()
    base_path = root / CORPUS_REL_PATH
    live_path = root / LIVE_UPDATES_REL_PATH

    base_data: Dict[str, Any] = {
        "schema_version": "5.1.0",
        "corpus_title": "Human Organoid & Mucosal Raw-Transcriptome Natural Product Reference Registry",
        "last_curated_utc": "",
        "studies": [],
    }
    if base_path.is_file():
        base_data = json.loads(base_path.read_text(encoding="utf-8"))

    studies: List[Dict[str, Any]] = list(base_data.get("studies", []))
    seen_acc: Set[str] = set()
    for st in studies:
        st["model_tier_label_ko"] = MODEL_TIER_LABELS_KO.get(st.get("model_tier", ""), st.get("model_tier", ""))
        for acc in st.get("raw_accessions", []):
            seen_acc.add(str(acc).upper())

    last_live_sync = None
    live_added_count = 0
    if live_path.is_file():
        try:
            live_data = json.loads(live_path.read_text(encoding="utf-8"))
            last_live_sync = live_data.get("last_routine_sync_utc")
            for item in live_data.get("discovered_studies", []):
                p_acc = str(item.get("primary_accession", "")).upper()
                if p_acc and p_acc not in seen_acc:
                    seen_acc.add(p_acc)
                    item["model_tier_label_ko"] = MODEL_TIER_LABELS_KO.get(
                        item.get("model_tier", "human_3d_organoid"),
                        "실시간 정기 수집 오르가노이드 생데이터",
                    )
                    studies.append(item)
                    live_added_count += 1
        except Exception as exc:
            logger.warning("Failed reading live organoid updates: %s", exc)

    organ_counts: Dict[str, int] = {}
    tier_counts: Dict[str, int] = {}
    for st in studies:
        org = str(st.get("stage8_organ", "Other"))
        organ_counts[org] = organ_counts.get(org, 0) + 1
        mt = str(st.get("model_tier", "human_3d_organoid"))
        tier_counts[mt] = tier_counts.get(mt, 0) + 1

    return {
        "schema_version": base_data.get("schema_version", "5.1.0"),
        "corpus_title": base_data.get("corpus_title", ""),
        "last_curated_utc": base_data.get("last_curated_utc", ""),
        "last_routine_sync_utc": last_live_sync or base_data.get("last_curated_utc", ""),
        "total_studies": len(studies),
        "curated_core_count": len(base_data.get("studies", [])),
        "live_discovered_count": live_added_count,
        "tier_counts": tier_counts,
        "organ_counts": organ_counts,
        "studies": studies,
    }


def _infer_organ_and_lpfs_from_text(text: str) -> Tuple[str, List[str]]:
    tl = text.lower()
    if any(k in tl for k in ("colonic", "colonoid", "intestinal", "enteroid", "colitis", "ibd", "colorectal", "enterocolitis")):
        return "Colon_Mucosal_Barrier (대장·점막장벽)", ["ZS10", "ZS04", "ZS28", "ZS24"]
    if any(k in tl for k in ("gastric", "gastroid", "stomach", "gastritis", "ulcer")):
        return "Colon_Mucosal_Barrier (대장·점막장벽)", ["ZS07", "ZS04", "ZS28", "ZS34"]
    if any(k in tl for k in ("liver", "hepatic", "hepatocyte", "biliary", "cholangio", "pancrea")):
        return "Liver_Hepatobiliary (간·담즙대사)", ["ZS05", "ZS08", "ZS28", "ZS53"]
    if any(k in tl for k in ("airway", "lung", "pulmonary", "bronchial", "nasal", "respiratory")):
        return "Immune_Macrophage_Treg (면역·항염)", ["ZS03", "ZS16", "ZS24", "ZS39"]
    if any(k in tl for k in ("kidney", "renal", "tubuloid", "nephro", "glomerul")):
        return "Kidney_Renal_Fluid (신장·수분전해질)", ["ZS06", "ZS11", "ZS31", "ZS34"]
    if any(k in tl for k in ("brain", "cerebral", "forebrain", "cortical", "neural", "retinal")):
        return "Brain_Neuro_Vagal (뇌신경·자율신경)", ["ZS01", "ZS50", "ZS34"]
    if any(k in tl for k in ("cardiac", "heart", "cardioid", "vascular", "endothelial", "cervical", "endometrial")):
        return "Vascular_Endothelium (심혈관·내피)", ["ZS02", "ZS12", "ZS34"]
    return "Immune_Macrophage_Treg (면역·항염)", ["ZS24", "ZS39", "ZS53"]


def refresh_human_organoid_transcriptome_registry(
    project_root: Optional[Path] = None,
    max_per_query: int = 20,
    timeout_sec: int = 12,
) -> Dict[str, Any]:
    """
    Routine periodic live discovery harvester:
    Queries NCBI GEO DataSets (`db=gds`) and Europe PMC for newly deposited human organoid &
    mucosal raw-transcriptome studies involving herbal medicines or natural products.
    Safe offline fallback: never raises if network is unavailable; preserves existing corpus.
    """
    root = (project_root or Path(__file__).resolve().parent).resolve()
    current = load_organoid_transcriptome_corpus(root)
    existing_accs: Set[str] = set()
    existing_pmids: Set[str] = set()
    for st in current["studies"]:
        for acc in st.get("raw_accessions", []):
            existing_accs.add(str(acc).upper())
        if st.get("pmid"):
            existing_pmids.add(str(st["pmid"]))

    live_path = root / LIVE_UPDATES_REL_PATH
    persisted_live: List[Dict[str, Any]] = []
    if live_path.is_file():
        try:
            persisted_live = list(json.loads(live_path.read_text(encoding="utf-8")).get("discovered_studies", []))
        except Exception:
            persisted_live = []

    newly_added: List[Dict[str, Any]] = []
    errors: List[str] = []
    queried_sources = 0

    def _http_json(url: str) -> Dict[str, Any]:
        req = urllib.request.Request(url, headers={"User-Agent": "NP-QuadAxis-OrganoidRadar/5.1"})
        with urllib.request.urlopen(req, timeout=timeout_sec) as resp:
            return json.loads(resp.read().decode("utf-8", errors="replace"))

    # 1. NCBI GEO DataSets (db=gds)
    gds_uids: List[str] = []
    seen_uid: Set[str] = set()
    for q in ROUTINE_NCBI_GDS_QUERIES:
        try:
            u = (
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds&retmode=json"
                f"&retmax={int(max_per_query)}&term={urllib.parse.quote(q)}"
            )
            r = _http_json(u)
            queried_sources += 1
            for uid in r.get("esearchresult", {}).get("idlist", []):
                if uid not in seen_uid:
                    seen_uid.add(uid)
                    gds_uids.append(uid)
            time.sleep(0.25)
        except Exception as exc:
            errors.append(f"NCBI_GDS: {exc}")

    if gds_uids:
        try:
            chunk = gds_uids[:40]
            u_sum = (
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gds&retmode=json&id="
                + ",".join(chunk)
            )
            rm = _http_json(u_sum).get("result", {})
            for uid in chunk:
                it = rm.get(uid)
                if not isinstance(it, dict):
                    continue
                acc = str(it.get("accession", "")).strip().upper()
                title = str(it.get("title", "")).strip()
                summary = str(it.get("summary", "")).strip()
                full_hay = f"{title} {summary}"
                if not acc.startswith("GSE") or acc in existing_accs:
                    continue
                if not GENUINE_NP_KEYWORDS_RE.search(full_hay):
                    continue
                bp = str(it.get("bioproject", "")).strip()
                pmids = [str(p) for p in (it.get("pubmedids") or []) if str(p).strip()]
                accs = [acc] + ([bp] if bp else [])
                org_key, lpfs = _infer_organ_and_lpfs_from_text(full_hay)
                is_3d = any(w in full_hay.lower() for w in ("organoid", "colonoid", "enteroid", "gastroid", "tubuloid"))
                matched_np = sorted(set(m.group(0) for m in GENUINE_NP_KEYWORDS_RE.finditer(full_hay)))[:6]
                rec = {
                    "study_id": f"HORG_LIVE_{acc}",
                    "title": title,
                    "journal": "NCBI GEO Deposited Transcriptome Series",
                    "year": int(str(it.get("pdat", "2026"))[:4]) if str(it.get("pdat", ""))[:4].isdigit() else 2026,
                    "pmid": pmids[0] if pmids else "",
                    "doi": "",
                    "raw_accessions": accs,
                    "primary_accession": acc,
                    "raw_data_url": f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}",
                    "assay_type": str(it.get("gdstype") or "RNA-seq"),
                    "n_samples": int(it["n_samples"]) if str(it.get("n_samples", "")).isdigit() else 0,
                    "model_tier": "human_3d_organoid" if is_3d else "human_mucosal_epithelial_model",
                    "donor_origin": "Human Organoid / Mucosal GEO Series (Auto-Harvested)",
                    "organ_system_ko": "정기 자동수집 인간 오르가노이드·점막 전사체",
                    "stage8_organ": org_key,
                    "matched_lpf_ids": lpfs,
                    "intervention_category": "purified_phytochemical",
                    "formula_or_agent_ko": ", ".join(matched_np) or "Natural Product Intervention",
                    "matched_herbs_ko": [],
                    "matched_compounds": matched_np,
                    "up_genes": [],
                    "down_genes": [],
                    "key_finding_ko": summary[:360] + ("…" if len(summary) > 360 else ""),
                    "translational_guardrail_ko": "정기 수집된 신규 GEO 생데이터이므로 원문 농도·기증자 조직 조건을 확인 후 해석함.",
                }
                existing_accs.add(acc)
                persisted_live.append(rec)
                newly_added.append(rec)
        except Exception as exc:
            errors.append(f"NCBI_ESUMMARY: {exc}")

    # 2. Europe PMC REST check
    for eq in ROUTINE_EUROPEPMC_QUERIES:
        try:
            u_ep = (
                "https://www.ebi.ac.uk/europepmc/webservices/rest/search?resultType=core&format=json"
                f"&pageSize={int(max_per_query)}&query={urllib.parse.quote(eq)}"
            )
            r_ep = _http_json(u_ep)
            queried_sources += 1
            for art in r_ep.get("resultList", {}).get("result", []):
                pmid = str(art.get("pmid") or "").strip()
                if pmid and pmid in existing_pmids:
                    continue
                title = str(art.get("title") or "").strip()
                abst = str(art.get("abstractText") or "").strip()
                hay = f"{title} {abst}"
                if not GENUINE_NP_KEYWORDS_RE.search(hay):
                    continue
                accs = sorted(set(ACCESSION_RE.findall(hay)))
                if not accs or any(a.upper() in existing_accs for a in accs):
                    continue
                p_acc = accs[0].upper()
                org_key, lpfs = _infer_organ_and_lpfs_from_text(hay)
                matched_np = sorted(set(m.group(0) for m in GENUINE_NP_KEYWORDS_RE.finditer(hay)))[:6]
                raw_url = (
                    f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={p_acc}"
                    if p_acc.startswith("GSE")
                    else (
                        f"https://www.ncbi.nlm.nih.gov/bioproject/{p_acc}"
                        if p_acc.startswith("PRJNA")
                        else f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/"
                    )
                )
                rec = {
                    "study_id": f"HORG_LIVE_{p_acc}",
                    "title": title,
                    "journal": str(art.get("journalInfo", {}).get("journal", {}).get("title") or "Europe PMC"),
                    "year": int(art["pubYear"]) if str(art.get("pubYear", "")).isdigit() else 2026,
                    "pmid": pmid,
                    "doi": str(art.get("doi") or ""),
                    "raw_accessions": accs,
                    "primary_accession": p_acc,
                    "raw_data_url": raw_url,
                    "assay_type": "RNA-seq / Transcriptomics",
                    "n_samples": 0,
                    "model_tier": "human_3d_organoid",
                    "donor_origin": "Human Organoid Literature (Europe PMC Auto-Harvested)",
                    "organ_system_ko": "정기 자동수집 인간 오르가노이드 전사체",
                    "stage8_organ": org_key,
                    "matched_lpf_ids": lpfs,
                    "intervention_category": "purified_phytochemical",
                    "formula_or_agent_ko": ", ".join(matched_np) or "Herbal / Phytochemical",
                    "matched_herbs_ko": [],
                    "matched_compounds": matched_np,
                    "up_genes": [],
                    "down_genes": [],
                    "key_finding_ko": re.sub(r"<[^>]+>", " ", abst)[:360],
                    "translational_guardrail_ko": "Europe PMC 정기 스캔으로 발견된 생데이터 공개 연구임.",
                }
                existing_accs.add(p_acc)
                if pmid:
                    existing_pmids.add(pmid)
                persisted_live.append(rec)
                newly_added.append(rec)
        except Exception as exc:
            errors.append(f"EUROPE_PMC: {exc}")

    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    live_path.parent.mkdir(parents=True, exist_ok=True)
    live_payload = {
        "last_routine_sync_utc": now_utc,
        "queried_endpoints": queried_sources,
        "newly_added_in_last_run": len(newly_added),
        "discovered_studies": persisted_live,
        "warnings": errors[:5],
    }
    live_path.write_text(json.dumps(live_payload, ensure_ascii=False, indent=2), encoding="utf-8")

    merged = load_organoid_transcriptome_corpus(root)
    return {
        "ok": True,
        "sync_mode": "online_harvest" if queried_sources > 0 else "offline_cached_fallback",
        "last_routine_sync_utc": now_utc,
        "queried_endpoints": queried_sources,
        "newly_discovered_count": len(newly_added),
        "total_studies": merged["total_studies"],
        "warnings": errors[:4],
    }


def match_organoid_transcriptome_evidence(
    project_root: Optional[Path] = None,
    herb_names_ko: Optional[Sequence[str]] = None,
    compound_names: Optional[Sequence[str]] = None,
    active_lpf_ids: Optional[Sequence[str]] = None,
    organ_demand: Optional[Dict[str, float]] = None,
    drug_gene_vector: Optional[Dict[str, float]] = None,
    patient_demand_genes: Optional[Dict[str, float]] = None,
    top_k: int = 6,
) -> List[Dict[str, Any]]:
    """
    Matches a pipeline cohort OR a QTMIG patient endotype + top candidate prescriptions
    against the Human Organoid & Mucosal Raw-Transcriptome Reference Corpus.

    Computes a transparent multi-evidence score & Human Organoid Transcriptome Concordance Score (`HOTCS`):
      - Herb identity overlap (`matched_herbs_ko`)
      - Bioactive compound / gut-metabolite overlap (`matched_compounds`)
      - Anatomical & Pathophysiological LPF overlap (`matched_lpf_ids` + `stage8_organ`)
      - Empirical DEG direction concordance (`up_genes` / `down_genes` vs predicted drug gene vector or reversed patient demand)
    """
    corpus = load_organoid_transcriptome_corpus(project_root)
    herb_norm_map = {_normalize_token(h): str(h) for h in (herb_names_ko or []) if str(h).strip()}
    comp_norm_map = {_normalize_token(c): str(c) for c in (compound_names or []) if str(c).strip()}
    lpf_set = {str(z).strip().upper() for z in (active_lpf_ids or []) if str(z).strip()}
    org_dem = organ_demand or {}
    drug_vec = {str(g).upper(): float(v) for g, v in (drug_gene_vector or {}).items()}
    pat_vec = {str(g).upper(): float(v) for g, v in (patient_demand_genes or {}).items()}

    scored: List[Tuple[float, Dict[str, Any]]] = []
    for st in corpus["studies"]:
        # 1. Herb match
        matched_herbs: List[str] = []
        for sh in st.get("matched_herbs_ko", []):
            nh = _normalize_token(sh)
            if nh in herb_norm_map:
                matched_herbs.append(sh)
            else:
                for qn, orig_h in herb_norm_map.items():
                    if len(nh) >= 2 and (nh in qn or qn in nh):
                        matched_herbs.append(orig_h)
                        break
        matched_herbs = list(dict.fromkeys(matched_herbs))

        # 2. Compound / Gut metabolite match
        matched_comps: List[str] = []
        for sc in st.get("matched_compounds", []):
            nc = _normalize_token(sc)
            if nc in comp_norm_map:
                matched_comps.append(sc)
            else:
                for qc in comp_norm_map:
                    if len(nc) >= 5 and (nc in qc or qc in nc):
                        matched_comps.append(sc)
                        break
        matched_comps = list(dict.fromkeys(matched_comps))

        # 3. LPF & Organ compartment alignment
        st_lpfs = [z for z in st.get("matched_lpf_ids", []) if z in lpf_set]
        org_w = float(org_dem.get(st.get("stage8_organ", ""), 0.0))

        # 4. Empirical DEG directional concordance (HOTCS)
        concordant_genes: List[str] = []
        tested_deg_n = 0
        concordant_n = 0
        for ug in st.get("up_genes", []):
            gu = str(ug).upper()
            if gu in drug_vec and abs(drug_vec[gu]) > 0.03:
                tested_deg_n += 1
                if drug_vec[gu] > 0:
                    concordant_n += 1
                    concordant_genes.append(f"{gu}↑")
            elif gu in pat_vec and abs(pat_vec[gu]) > 0.10:
                tested_deg_n += 1
                if pat_vec[gu] < 0:  # Depleted protective hub restored (+) by organoid intervention
                    concordant_n += 1
                    concordant_genes.append(f"{gu}↑(복구)")

        for dg in st.get("down_genes", []):
            gd = str(dg).upper()
            if gd in drug_vec and abs(drug_vec[gd]) > 0.03:
                tested_deg_n += 1
                if drug_vec[gd] < 0:
                    concordant_n += 1
                    concordant_genes.append(f"{gd}↓")
            elif gd in pat_vec and abs(pat_vec[gd]) > 0.10:
                tested_deg_n += 1
                if pat_vec[gd] > 0:  # Overexpressed pathological driver suppressed (-) by organoid intervention
                    concordant_n += 1
                    concordant_genes.append(f"{gd}↓(억제)")

        hotcs = round(concordant_n / max(tested_deg_n, 1), 3) if tested_deg_n > 0 else 0.0

        s_herb = min(1.0, 0.52 * len(matched_herbs))
        s_comp = min(1.0, 0.55 * len(matched_comps))
        s_lpf = min(1.0, 0.34 * len(st_lpfs) + 1.15 * org_w)
        s_deg = hotcs * min(1.0, tested_deg_n / 3.0)

        tier_mult = MODEL_TIER_WEIGHTS.get(st.get("model_tier", "human_3d_organoid"), 0.90)
        relevance = tier_mult * (0.34 * max(s_herb, s_comp) + 0.16 * min(1.0, s_herb + s_comp) + 0.26 * s_lpf + 0.24 * s_deg)

        if relevance < 0.14 or (not matched_herbs and not matched_comps and len(st_lpfs) < 2 and concordant_n < 2):
            continue

        reasons: List[str] = []
        if matched_herbs:
            reasons.append(f"구성 본초 일치({', '.join(matched_herbs[:4])})")
        if matched_comps:
            reasons.append(f"활성 성분·대사체 일치({', '.join(matched_comps[:3])})")
        if st_lpfs:
            reasons.append(f"병태 인자 정합({', '.join(st_lpfs[:4])})")
        if concordant_genes:
            reasons.append(f"인간 오르가노이드 전사체 방향 일치({', '.join(concordant_genes[:5])})")

        scored.append((
            relevance,
            {
                "study_id": st["study_id"],
                "title": st["title"],
                "journal": st.get("journal", ""),
                "year": st.get("year", 2026),
                "pmid": st.get("pmid", ""),
                "doi": st.get("doi", ""),
                "primary_accession": st["primary_accession"],
                "raw_accessions": st.get("raw_accessions", []),
                "raw_data_url": st.get("raw_data_url", ""),
                "assay_type": st.get("assay_type", ""),
                "n_samples": st.get("n_samples", 0),
                "model_tier": st.get("model_tier", ""),
                "model_tier_label_ko": st.get("model_tier_label_ko", ""),
                "donor_origin": st.get("donor_origin", ""),
                "organ_system_ko": st.get("organ_system_ko", ""),
                "stage8_organ": st.get("stage8_organ", ""),
                "formula_or_agent_ko": st.get("formula_or_agent_ko", ""),
                "matched_herbs_ko": matched_herbs,
                "matched_compounds": matched_comps,
                "matched_lpf_ids": st_lpfs,
                "concordant_deg_directions": concordant_genes[:7],
                "hotcs_direction_concordance": hotcs,
                "relevance_score": round(relevance, 4),
                "match_rationale_ko": " · ".join(reasons),
                "key_finding_ko": st.get("key_finding_ko", ""),
                "translational_guardrail_ko": st.get("translational_guardrail_ko", ""),
            },
        ))

    scored.sort(key=lambda x: x[0], reverse=True)
    return [x[1] for x in scored[: max(1, int(top_k))]]


def main() -> None:
    parser = argparse.ArgumentParser(description="Human Organoid & Mucosal Raw-Transcriptome Registry & Routine Harvester")
    parser.add_argument("--refresh", action="store_true", help="Run routine live NCBI GEO + Europe PMC discovery sync")
    parser.add_argument("--match-herbs", type=str, default="", help="Comma-separated Korean herb names to test evidence matching")
    parser.add_argument("--match-compounds", type=str, default="", help="Comma-separated compound names to test evidence matching")
    args = parser.parse_args()

    root = Path(__file__).resolve().parent
    if args.refresh:
        sync_res = refresh_human_organoid_transcriptome_registry(root)
        print(json.dumps(sync_res, ensure_ascii=False, indent=2))

    corpus = load_organoid_transcriptome_corpus(root)
    print(
        f"[Human Organoid NP Transcriptome Registry] total={corpus['total_studies']} "
        f"(curated={corpus['curated_core_count']}, live={corpus['live_discovered_count']}) "
        f"last_sync={corpus['last_routine_sync_utc']}"
    )

    if args.match_herbs or args.match_compounds:
        herbs = [x.strip() for x in args.match_herbs.split(",") if x.strip()]
        comps = [x.strip() for x in args.match_compounds.split(",") if x.strip()]
        hits = match_organoid_transcriptome_evidence(root, herb_names_ko=herbs, compound_names=comps, top_k=5)
        print(json.dumps(hits, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
