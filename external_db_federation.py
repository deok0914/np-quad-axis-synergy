"""
Stage 0: Universal 9-Database Natural Product & Traditional Medicine Federation Engine (`external_db_federation.py`).
Connects and harmonizes across 9 global & East-Asian natural product knowledgebases using
RDKit Canonical Tautomer `InChIKey-14` (chemical Rosetta Stone) and `NCBI Taxonomy / Latin Binomial`:

  1. LOTUS (Natural Products Online / Wikidata) — Live REST API taxon -> phytochemicals & structures
  2. COCONUT 2.0 (Open Natural Products Collection) — Cross-registry CNP IDs & CSV/SDF bulk ETL
  3. KNApSAcK (Species-Metabolite DB) — Live HTTP species/metabolite parser (`C000xxxxx`) & flat-file ETL
  4. NPASS 2.0 (Natural Product Activity & Species Source) — Quantitative `IC50`/`Ki`/`Kd` (`NPCxxxxxx`) ETL
  5. SuperNatural 3.0 — 449k NP structures, MoA & toxicity (`SN00xxxxxx`) SDF/CSV ETL
  6. TM-MC 2.0 (KIOM 동북아 전통의학 소재·성분 DB) — `medicinal_material` / `chemical_protein` Excel/CSV ETL
  7. ETCM 2.0 (Encyclopedia of Traditional Chinese Medicine) — Herbs, Formulas, Q-markers, Meridian ETL
  8. Theobroma / FooDB / Polyphenol-Xanthine Atlas — Cacao/botanical flavan-3-ols, procyanidins, methylxanthines
  9. KORE-Map (KIOM 한약재 유도 전사체 약리지도) — Drug-induced RNA-seq perturbation DEG signature ETL
"""

from __future__ import annotations

import hashlib
import json
import logging
import re
from pathlib import Path
from typing import Any, Dict, List, Optional
from urllib.parse import quote

import duckdb
import pandas as pd
import requests
from rdkit import Chem
from rdkit.Chem import Descriptors

from herbal_gut_metabolism_pipeline import standardize_smiles

logger = logging.getLogger("external_db_federation")


DB_REGISTRY_SPEC: List[Dict[str, str]] = [
    {
        "db_code": "LOTUS",
        "full_name": "LOTUS — Natural Products Online (Wikidata)",
        "scale": "276,000+ NPs / 36,000+ Taxa",
        "mode": "Live_REST_API + Bulk_JSON_SDF",
        "join_key": "InChIKey-14 + Plant Latin Binomial",
        "endpoint_or_file": "https://lotus.naturalproducts.net/api/search/simple",
        "role": "임의 학명(예: Theobroma cacao, Artemisia annua) 실시간 식물화학 성분·배당체/아글리콘 자동 추출",
    },
    {
        "db_code": "COCONUT_2",
        "full_name": "COCONUT 2.0 — Collection of Open Natural Products",
        "scale": "695,000+ Standardized NPs",
        "mode": "Live_CrossRef + CSV_SDF_Importer",
        "join_key": "InChIKey-14 (CNPxxxxxxx)",
        "endpoint_or_file": "data/external_imports/coconut_csv_lite.csv",
        "role": "63개 오픈 천연물 컬렉션 통합 구조 표준화 및 ClassyFire 화학 분류 매핑",
    },
    {
        "db_code": "KNAPSACK",
        "full_name": "KNApSAcK Family Species-Metabolite DB (NAIST)",
        "scale": "63,000+ Metabolites / 140,000+ Species Pairs",
        "mode": "Live_HTTP_Query + TSV_Importer",
        "join_key": "C_ID (C000xxxxx) + Latin Binomial",
        "endpoint_or_file": "http://www.knapsackfamily.com/knapsack_core/result.php",
        "role": "식물 종-대사체 출현 관계 검증 및 식용·약용 식물 대사체 스펙트럼 보강",
    },
    {
        "db_code": "NPASS_2",
        "full_name": "NPASS 2.0 — NP Activity & Species Source (BIDD)",
        "scale": "96,000+ NPs / 446,000+ Quantitative Assays",
        "mode": "DropIn_TSV_Importer + PubChem_Xref",
        "join_key": "InChIKey-14 (NPCxxxxxx) + UniProt/GeneSymbol",
        "endpoint_or_file": "data/external_imports/npass_activities.tsv",
        "role": "Stage 2 Tier1A 정량 생리활성(IC50, Ki, Kd, EC50) 및 부위별 함량(mg/g) 공급",
    },
    {
        "db_code": "SUPERNATURAL_3",
        "full_name": "SuperNatural 3.0 (Charite Berlin)",
        "scale": "449,000+ NPs & Derivatives",
        "mode": "DropIn_SDF_CSV_Importer",
        "join_key": "InChIKey-14 (SN00xxxxxx)",
        "endpoint_or_file": "data/external_imports/supernatural3.csv",
        "role": "작용기전(MoA) 예측, 구조 기반 경로 매핑 및 Stage 8 독성 프로파일 보강",
    },
    {
        "db_code": "TM_MC_2",
        "full_name": "TM-MC 2.0 (한국한의학연구원 KIOM 동북아 전통약재 DB)",
        "scale": "600+ 한·중·일 약재 / 34,000+ 성분",
        "mode": "Native_DuckDB_Schema + XLSX_CSV_Importer",
        "join_key": "Korean/Latin Herb Name + InChIKey-14",
        "endpoint_or_file": "data/external_imports/tmmc2_medicinal_compound.csv",
        "role": "대한약전·동의보감·중화본초 기준 본초-성분-문헌(PMID) 정밀 매핑",
    },
    {
        "db_code": "ETCM_2",
        "full_name": "ETCM 2.0 — Encyclopedia of Traditional Chinese Medicine",
        "scale": "400+ Herbs / 3,900+ Formulas / Q-Markers",
        "mode": "Native_DuckDB_Schema + CSV_Importer",
        "join_key": "Formula/Herb PinYin-Latin + InChIKey-14",
        "endpoint_or_file": "data/external_imports/etcm2_formulas.csv",
        "role": "방제 배합·약전 지표성분(Q-Marker)·사기오미·귀경(Stage 8 장기 트로피즘) 연결",
    },
    {
        "db_code": "THEOBROMA_FOODB",
        "full_name": "Theobroma / FooDB / PhytoHub Polyphenol-Xanthine Atlas",
        "scale": "70,000+ Phytochemicals & Food/Botanical Bioactives",
        "mode": "Seeded_Cacao_Polyphenol_Module + CSV_Importer",
        "join_key": "InChIKey-14 (FDBxxxxxx)",
        "endpoint_or_file": "data/external_imports/theobroma_foodb.csv",
        "role": "테오브로마(카카오) 메틸잔틴·플라반-3-올·프로시아니딘 및 장내 발레로락톤 대사 모델링",
    },
    {
        "db_code": "KORE_MAP",
        "full_name": "KORE-Map (KIOM 한약재 유도 전사체 약리지도)",
        "scale": "한약재·보익약 처리 RNA-seq DEG 섭동 매트릭스",
        "mode": "Stage9_Connectivity_Engine + DEG_CSV_Importer",
        "join_key": "HGNC Gene Symbol x Log2FC Perturbation Vector",
        "endpoint_or_file": "data/external_imports/koremap_perturbation_ signatures.csv",
        "role": "Stage 9 질환 전사체 역전 연결성 점수(KORE-Map Reversal Connectivity) 정량 검증",
    },
    {
        "db_code": "UNIPROT_TOXPROT",
        "full_name": "UniProtKB Tox-Prot & VenomZone (SIB Swiss-Prot)",
        "scale": "7,800+ Curated Animal Venom & Toxin Peptides",
        "mode": "Live_UniProt_REST + Offline_Curated_Seed",
        "join_key": "UniProt Accession (KW-0800) + Ion-Channel/GPCR Target",
        "endpoint_or_file": "https://rest.uniprot.org/uniprotkb/search",
        "role": "[주사·약침 정제 베놈 전용] 정제 봉독(Melittin/Apamin)·오공/전갈(Nav1.7)·수질(Hirudin) 펩타이드 표적 매핑 (경구 단백분해 분리)",
    },
    {
        "db_code": "VENOMKB_2",
        "full_name": "VenomKB v2.0 (Columbia Structured Venom-Therapeutic DB)",
        "scale": "39,000+ Venom-Target-Disease Semantic Records",
        "mode": "Curated_Parenteral_Ontology + JSON_Importer",
        "join_key": "Venom Peptide ID -> Human Gene Perturbation Signature",
        "endpoint_or_file": "animal_venom_cell_db.py",
        "role": "[주사·약침 전용] 베놈 펩타이드의 통각(SCN9A/TRPV1/P2RX7)·활막항염(RELA)·신경가소성(SKCa) 적응증 연결",
    },
    {
        "db_code": "DBAASP_3",
        "full_name": "DBAASP v3 (NAR Membrane-Active & Cytotoxic Peptide DB)",
        "scale": "22,000+ Membrane-Active Peptides & RBC HC50 Assays",
        "mode": "Parenteral_Hemolysis_Safety_Calibrator",
        "join_key": "Amphipathic Helicity -> Erythrocyte HC50 & Mast-Cell Gate",
        "endpoint_or_file": "animal_venom_cell_db.py",
        "role": "[주사 안전성 하드게이트] 막활성 펩타이드 적혈구 막공형성 용혈 상한·PLA2 알레르겐 제거·정맥(IV) 투여 원천차단 감사",
    },
    {
        "db_code": "THPDB_2",
        "full_name": "THPdb2 (NAR Clinical Therapeutic Peptides & PDRN Biologics DB)",
        "scale": "FDA/Clinical Validated Peptides & Polynucleotides",
        "mode": "Route_Bioavailability_PKPD_Engine",
        "join_key": "Biologic ID -> ADORA2A (PDRN) / F2 (Hirudin) & GI-Proteolysis Gate",
        "endpoint_or_file": "animal_venom_cell_db.py",
        "role": "[경구·주사 생체이용률 분리] 경구 위장 효소분해(F_oral < 2%) vs 주사 원형 조직재생(PDRN A2A·정제 펩타이드) 약동학 분기",
    },
    {
        "db_code": "MATRISOMEDB2_EXOCARTA",
        "full_name": "MatrisomeDB 2.0 & ExoCarta (NAR Mammalian ECM & Cell Secretome DB)",
        "scale": "Mammalian Tissue Matrikines, Oligopeptides & sEV Cargo",
        "mode": "Dual_Split_Depyrogenated_Parenteral_vs_Oral_Matrix",
        "join_key": "Matrikine Motif (Cyclo-Pro-Gly, Pro-Hyp) -> IGF1R/AKT1/SIRT1/MMP9",
        "endpoint_or_file": "animal_venom_cell_db.py",
        "role": "[동물세포·조직 치료물질] <5–10 kDa 탈단백 정제 자하거·녹용 약침 분획 vs 경구 소화분해 동물성 원약재 엄격 분리",
    },
]


def query_lotus_taxon_or_compound(
    query: str,
    max_compounds: int = 18,
    cache_dir: Optional[Path] = None,
) -> Dict[str, Any]:
    """Queries LOTUS (Natural Products Online) live REST API by plant Latin binomial
    (e.g. 'Theobroma cacao', 'Artemisia annua', 'Centella asiatica', 'Panax ginseng')
    or compound name, returning standardized RDKit-validated constituents ready for Stage 1~10."""
    q = query.strip()
    if not q:
        raise ValueError("검색어(식물 학명 또는 성분명)를 입력해 주세요.")

    cfile = None
    if cache_dir:
        cache_dir.mkdir(parents=True, exist_ok=True)
        hkey = hashlib.md5(f"{q.lower()}:{max_compounds}".encode("utf-8")).hexdigest()[:16]
        cfile = cache_dir / f"lotus_{hkey}.json"
        if cfile.is_file():
            return json.loads(cfile.read_text(encoding="utf-8"))

    r = requests.get(
        "https://lotus.naturalproducts.net/api/search/simple",
        params={"query": q},
        timeout=14,
    )
    if r.status_code != 200:
        raise ValueError(f"LOTUS API 응답 오류 (HTTP {r.status_code})")

    nps = r.json().get("naturalProducts", [])
    compounds: List[Dict[str, Any]] = []
    seen_ik14: set[str] = set()

    for item in nps:
        smi = str(item.get("smiles") or "").strip()
        if not smi:
            continue
        st = standardize_smiles(smi)
        if not st:
            continue
        ik14 = str(st["inchikey_14"])
        if ik14 in seen_ik14:
            continue
        mol = st["mol"]
        mw = round(Descriptors.MolWt(mol), 2)
        if mw < 110.0 or mw > 1350.0:
            continue
        seen_ik14.add(ik14)

        lotus_id = str(item.get("lotus_id") or "")
        raw_name = str(item.get("traditional_name") or item.get("iupac_name") or lotus_id or f"NP_{ik14[:8]}").strip()
        clean_name = re.sub(r"\s+", "_", raw_name)[:42]
        has_sugar = bool(item.get("contains_sugar", False))
        tpsa = Chem.rdMolDescriptors.CalcTPSA(mol)

        compounds.append({
            "compound_name": clean_name,
            "smiles": str(st["std_smiles"]),
            "inchikey": str(st["inchikey"]),
            "lotus_id": lotus_id,
            "wikidata_id": str(item.get("wikidata_id") or ""),
            "mw": mw,
            "contains_sugar": has_sugar,
            "is_blood_absorbed": bool((not has_sugar) and mw <= 480.0 and tpsa <= 130.0),
            "effective_mg_g": 16.0 if has_sugar else 11.0,
            "herb_source": f"LOTUS:{q}",
            "db_provenance": f"LOTUS({lotus_id})",
        })
        if len(compounds) >= max_compounds:
            break

    out = {
        "query": q,
        "source_db": "LOTUS_NaturalProducts_Online",
        "total_lotus_matches": len(nps),
        "n_standardized_returned": len(compounds),
        "compounds": compounds,
    }
    if cfile and compounds:
        cfile.write_text(json.dumps(out, ensure_ascii=False, indent=2), encoding="utf-8")
    return out


def query_knapsack_live(keyword: str, max_items: int = 12) -> List[Dict[str, str]]:
    """Queries KNApSAcK Core live web endpoint for species-metabolite records (`C000xxxxx`)."""
    try:
        url = f"http://www.knapsackfamily.com/knapsack_core/result.php?sname=all&word={quote(keyword.strip())}"
        r = requests.get(url, timeout=3.5)
        if r.status_code != 200:
            return []
        # Parse rows containing C000xxxxx IDs
        rows = re.findall(
            r"(C\d{8})</a></td><td[^>]*>([^<]+)</td><td[^>]*>([^<]+)</td><td[^>]*>([^<]+)</td><td[^>]*><i>([^<]+)</i>",
            r.text,
        )
        out = []
        for cid, cas, mname, mw, org in rows[:max_items]:
            out.append({
                "knapsack_id": cid.strip(),
                "cas_no": cas.strip(),
                "compound_name": mname.strip(),
                "mw": mw.strip(),
                "organism": org.strip(),
                "source_db": "KNApSAcK_Live",
            })
        return out
    except Exception:
        return []


def ingest_external_dropin_tables(project_root: Path) -> Dict[str, int]:
    """Scans `data/external_imports/` for user-dropped CSV/TSV files from TM-MC 2.0, COCONUT 2.0,
    NPASS 2.0, SuperNatural 3.0, ETCM 2.0, Theobroma/FooDB, or KORE-Map, standardizes structures
    to `InChIKey-14`, and registers them in DuckDB `external_federated_compounds`."""
    imp_dir = project_root / "data/external_imports"
    imp_dir.mkdir(parents=True, exist_ok=True)
    readme_p = imp_dir / "README_EXTERNAL_DB_DROPIN.md"
    if not readme_p.is_file():
        readme_p.write_text(
            "# 9대 천연물·전통의학 외부 DB 벌크 연동 폴더 (`data/external_imports/`)\n\n"
            "이 폴더에 아래 외부 DB에서 다운로드한 `.csv` 또는 `.tsv` 파일을 넣으면 `InChIKey-14` 기준으로 자동 표준화·병합됩니다:\n"
            "- `tmmc2_*.csv` (KIOM TM-MC 2.0)\n"
            "- `coconut_*.csv` (COCONUT 2.0)\n"
            "- `npass_*.tsv` (NPASS 2.0 정량 IC50/Ki 활성 및 종 함량)\n"
            "- `supernatural3_*.csv` (SuperNatural 3.0)\n"
            "- `etcm2_*.csv` (ETCM 2.0)\n"
            "- `knapsack_*.tsv` (KNApSAcK)\n"
            "- `theobroma_foodb_*.csv` (FooDB / PhytoHub / Cacao Polyphenols)\n"
            "- `koremap_*.csv` (KIOM KORE-Map 한약재 유도 RNA-seq Log2FC 매트릭스)\n",
            encoding="utf-8",
        )

    counts: Dict[str, int] = {}
    records: List[Dict[str, Any]] = []
    for fpath in sorted(imp_dir.glob("*.*")):
        if fpath.suffix.lower() not in {".csv", ".tsv"}:
            continue
        sep = "\t" if fpath.suffix.lower() == ".tsv" else ","
        try:
            df = pd.read_csv(fpath, sep=sep, nrows=50000)
        except Exception:
            continue
        smi_col = next((c for c in df.columns if "smiles" in c.lower()), None)
        name_col = next((c for c in df.columns if any(k in c.lower() for k in ("name", "compound", "metabolite"))), None)
        org_col = next((c for c in df.columns if any(k in c.lower() for k in ("species", "organism", "herb", "taxon", "latin"))), None)
        if not smi_col:
            continue
        n_ok = 0
        for _, r in df.iterrows():
            st = standardize_smiles(str(r.get(smi_col, "")))
            if not st:
                continue
            records.append({
                "source_file": fpath.name,
                "compound_name": str(r.get(name_col, st["inchikey_14"])),
                "organism": str(r.get(org_col, "")),
                "std_smiles": str(st["std_smiles"]),
                "inchikey": str(st["inchikey"]),
                "inchikey_14": str(st["inchikey_14"]),
            })
            n_ok += 1
        counts[fpath.name] = n_ok

    if records:
        db_path = project_root / "data/resolved/np_knowledgebase.duckdb"
        con = duckdb.connect(str(db_path))
        try:
            fed_df = pd.DataFrame(records)
            con.execute("CREATE OR REPLACE TABLE external_federated_compounds AS SELECT * FROM fed_df")
        finally:
            con.close()
    return counts
