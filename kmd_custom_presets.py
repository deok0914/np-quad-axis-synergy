"""
Personal Prescription & Clinic Customization Manager for Korean Medicine Practitioners
(`kmd_custom_presets.py`).

Enables practitioners and researchers who clone `NP Quad-Axis` from GitHub to:
  1. Design custom multi-herb prescriptions (custom gram dosages + processing methods including
     `raw`, `wine_fried`, `charred`, and `fermented`) in the WebApp (`MODE 03`) and save them
     persistently into `configs/custom_presets/kmd_personal_formulas.json`.
  2. Export / import personal prescription preset libraries as portable `.json` packs for backup
     or clinic-to-clinic academic sharing.
  3. Drop custom herb-phytochemical tables (`configs/custom_presets/custom_herb_compounds.csv`)
     to register new medicinal herbs or LC-QTOF-MS measured marker contents without editing code.
"""

from __future__ import annotations

import json
import re
import uuid
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List

PROJECT_ROOT = Path(__file__).resolve().parent
PRESET_DIR = PROJECT_ROOT / "configs" / "custom_presets"
PRESET_JSON_PATH = PRESET_DIR / "kmd_personal_formulas.json"
CUSTOM_COMPOUNDS_TEMPLATE_CSV = PRESET_DIR / "custom_herb_compounds_template.csv"

DEFAULT_SAMPLE_PRESETS: List[Dict[str, Any]] = [
    {
        "preset_id": "kmd_sample_oryeong_astragalus",
        "title_ko": "[맞춤예시] 오령산 가 황기12·단삼8 (신장-혈관내피 부종 가감방)",
        "author": "KMD Open-Source Template",
        "indication": "만성 부종 · 미세순환 정체 및 수분대사 불균형 맞춤 가감 예시",
        "created_at": "2026-12-14T09:00:00Z",
        "herbs": [
            {"herb_id": "H17", "name_ko": "택사", "grams": 10.0, "processing": "raw"},
            {"herb_id": "H18", "name_ko": "저령", "grams": 6.0, "processing": "raw"},
            {"herb_id": "H04", "name_ko": "백출", "grams": 6.0, "processing": "raw"},
            {"herb_id": "H16", "name_ko": "복령", "grams": 6.0, "processing": "raw"},
            {"herb_id": "H11", "name_ko": "계지", "grams": 4.0, "processing": "raw"},
            {"herb_id": "H09", "name_ko": "황기", "grams": 12.0, "processing": "raw"},
            {"herb_id": "H22", "name_ko": "단삼", "grams": 8.0, "processing": "wine_fried"},
        ],
    },
    {
        "preset_id": "kmd_sample_fermented_ginseng_compare",
        "title_ko": "[맞춤예시] 인삼·백출·감초 사전발효 vs 생용 비교방 (장내 효소 결손 환자용)",
        "author": "KMD Open-Source Template",
        "indication": "장내 미생물 β-glucosidase 저하 비응답자 대상 조건부 발효 비교 (균주별 CAZyme 특이성 · 대장 프리바이오틱 기질 감소 · UGT/SULT 재포합 및 트립토판 등 아미노산 대사부산물 하류정제 조건 점검용)",
        "created_at": "2026-12-14T09:00:00Z",
        "herbs": [
            {"herb_id": "H03", "name_ko": "인삼", "grams": 8.0, "processing": "fermented"},
            {"herb_id": "H04", "name_ko": "백출", "grams": 8.0, "processing": "raw"},
            {"herb_id": "H16", "name_ko": "복령", "grams": 8.0, "processing": "raw"},
            {"herb_id": "H06", "name_ko": "감초", "grams": 4.0, "processing": "wine_fried"},
        ],
    },
]


def ensure_preset_storage(root: Path = PROJECT_ROOT) -> Path:
    pdir = root / "configs" / "custom_presets"
    pdir.mkdir(parents=True, exist_ok=True)
    pjson = pdir / "kmd_personal_formulas.json"
    if not pjson.is_file():
        pjson.write_text(
            json.dumps({"version": "4.8", "presets": DEFAULT_SAMPLE_PRESETS}, ensure_ascii=False, indent=2),
            encoding="utf-8",
        )
    tmpl = pdir / "custom_herb_compounds_template.csv"
    if not tmpl.is_file():
        tmpl.write_text(
            "herb_name_ko,latin_name,compound_name,smiles,content_mg_g,processing_note\n"
            "발효홍삼예시,Panax ginseng (Fermented),Compound_K,CC(C)=CCCC(C)(OC1OC(CO)C(O)C(O)C1O)C1CCC2(C)C1C(O)CC1C3(C)CCC(O)C(C)(C)C3CCC12C,4.5,사전발효 전환 진세노사이드 예시\n",
            encoding="utf-8",
        )
    return pjson


def list_personal_presets(root: Path = PROJECT_ROOT) -> List[Dict[str, Any]]:
    pjson = ensure_preset_storage(root)
    try:
        data = json.loads(pjson.read_text(encoding="utf-8"))
        items = data.get("presets", [])
        return items if isinstance(items, list) else []
    except Exception:
        return list(DEFAULT_SAMPLE_PRESETS)


def save_personal_preset(
    title_ko: str,
    herbs: List[Dict[str, Any]],
    indication: str = "",
    author: str = "개인 맞춤 설계",
    preset_id: str = "",
    root: Path = PROJECT_ROOT,
) -> Dict[str, Any]:
    clean_title = title_ko.strip()
    if not clean_title:
        raise ValueError("처방 프리셋 이름을 입력해 주세요.")
    if not herbs or not isinstance(herbs, list):
        raise ValueError("최소 1종 이상의 본초를 배합해 주세요.")

    norm_herbs: List[Dict[str, Any]] = []
    for h in herbs:
        hid = str(h.get("herb_id", "")).strip()
        if not hid:
            continue
        grams = max(0.5, min(120.0, float(h.get("grams", 6.0))))
        proc = str(h.get("processing", "raw")).strip().lower()
        if proc not in {"raw", "wine_fried", "charred", "fermented"}:
            proc = "raw"
        norm_herbs.append({
            "herb_id": hid,
            "name_ko": str(h.get("name_ko", hid)).strip(),
            "grams": round(grams, 2),
            "processing": proc,
        })
    if not norm_herbs:
        raise ValueError("유효한 본초 항목이 없습니다.")

    slug_seed = re.sub(r"[^a-zA-Z0-9가-힣_]+", "_", clean_title).strip("_")[:28]
    pid = preset_id.strip() or f"kmd_{slug_seed}_{uuid.uuid4().hex[:6]}"
    entry = {
        "preset_id": pid,
        "title_ko": clean_title,
        "author": author.strip() or "개인 맞춤 설계",
        "indication": indication.strip() or "개인 맞춤형 가감 처방",
        "created_at": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "herbs": norm_herbs,
    }

    current = list_personal_presets(root)
    updated = [entry] + [x for x in current if x.get("preset_id") != pid]
    pjson = ensure_preset_storage(root)
    pjson.write_text(
        json.dumps({"version": "4.6", "presets": updated}, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    return entry


def delete_personal_preset(preset_id: str, root: Path = PROJECT_ROOT) -> bool:
    current = list_personal_presets(root)
    filtered = [x for x in current if x.get("preset_id") != preset_id]
    if len(filtered) == len(current):
        return False
    pjson = ensure_preset_storage(root)
    pjson.write_text(
        json.dumps({"version": "4.6", "presets": filtered}, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    return True


def import_personal_presets_bundle(raw_json_text: str, root: Path = PROJECT_ROOT) -> int:
    parsed = json.loads(raw_json_text)
    incoming = parsed.get("presets", parsed) if isinstance(parsed, dict) else parsed
    if not isinstance(incoming, list):
        raise ValueError("올바른 프리셋 JSON 배열 형식이 아닙니다.")
    count = 0
    for item in incoming:
        if isinstance(item, dict) and item.get("title_ko") and item.get("herbs"):
            save_personal_preset(
                title_ko=str(item["title_ko"]),
                herbs=list(item["herbs"]),
                indication=str(item.get("indication", "")),
                author=str(item.get("author", "외부 가져옴")),
                preset_id=str(item.get("preset_id", "")),
                root=root,
            )
            count += 1
    return count
