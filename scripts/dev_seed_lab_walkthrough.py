"""Seed the walkthrough store through the public API, the way an experimenter would.

Usage: python scripts/dev_seed_lab_walkthrough.py http://127.0.0.1:8820

Every record goes through /api/lab/submit, so each is checked and scored by
the real working model. The numbers are made up: they exist to give the error
ledger something to draw, and say so in their construct ids.

中文：通过公开 API 给走查用的存储灌入样例记录（用法见上）。每条都走 /api/lab/submit，
由真实的工作模型检查和打分。数字是编的，只为让误差账本有东西可画，构建体编号里已注明。
"""

from __future__ import annotations

import json
import sys
import urllib.error
import urllib.request

BASE = sys.argv[1] if len(sys.argv) > 1 else "http://127.0.0.1:8820"
SEQUENCES = {
    "S1": "MSTAGKVIKCKAAVLWELKKPMSRSELVKLKTHDPLVGVGTKVLDAVATMDESKFVLKELDSNADAVGAVGALVGVGNKVFDEMKK",
    "S2": "MKV IALKTLNEKMSTAGKVIKCKAAVLWELKKPMSRSELVKLKTHDPLVGVGTKVLDAVATMDESKFVLKELDSNADAVG".replace(" ", ""),
    "S3": "MSTAGKVIKCKAAVLWELKKPMSRSELVKLKTHDPLVGVGTKVLDAVATMDESKFVLKELDDNADAVGAVGALVGVGNKVFDEMKK",
}
BASE_ROW = {
    "organism": "Saccharomyces cerevisiae",
    "batch_id": "batch-01",
    "purity_percent": 95,
    "active_enzyme_conc": 100,
    "active_enzyme_unit": "nM",
    "denominator_method": "active_site_titration",
    "chain_confirmation_method": "intact mass LC-MS",
    "chain_confirmation_status": "confirmed",
    "ph": 7.5,
    "temperature_c": 30,
    "buffer": "50 mM Tris-HCl",
    "readout": "NADH 340 nm",
    "n_nonzero_points": 10,
    "consumption_percent": 4,
    "timepoints_in_window": 6,
    "technical_cv_percent": 5,
    "source_file": "seed.xlsx",
    "source_locator": "记录!A2",
    "operator": "走查脚本",
}
SUBSTRATES = {
    "ADH-BUTANOL": {"substrate_name": "1-butanol", "substrate_smiles": "CCCCCO",
                    "reaction": "butanol + NAD+ -> butanal + NADH"},
    "ADH-ETHANOL": {"substrate_name": "ethanol", "substrate_smiles": "CCO",
                    "reaction": "ethanol + NAD+ -> acetaldehyde + NADH"},
}
#: (campaign, sequence, kcat in s^-1, Km, Smax). Twenty-four learning-lane rows over
#: three constructs: enough independent groups for retraining to hold a split.
ROWS = [
    ("ADH-BUTANOL", "S1", 4.2, 180, 2000), ("ADH-BUTANOL", "S2", 0.8, 900, 6000),
    ("ADH-BUTANOL", "S3", 12.0, 60, 1200), ("ADH-BUTANOL", "S1", 3.1, 210, 2400),
    ("ADH-BUTANOL", "S2", 27.0, 40, 800), ("ADH-BUTANOL", "S3", 1.4, 1500, 9000),
    ("ADH-BUTANOL", "S1", 65.0, 25, 500), ("ADH-BUTANOL", "S2", 0.35, 3000, 20000),
    ("ADH-ETHANOL", "S1", 9.0, 400, 5000), ("ADH-ETHANOL", "S3", 2.2, 1200, 9000),
    ("ADH-ETHANOL", "S2", 18.0, 150, 2000), ("ADH-ETHANOL", "S1", 0.6, 2500, 15000),
    ("ADH-ETHANOL", "S3", 31.0, 30, 600), ("ADH-BUTANOL", "S1", 0.9, 700, 8000),
    ("ADH-ETHANOL", "S2", 4.5, 800, 10000), ("ADH-BUTANOL", "S3", 7.5, 90, 1100),
    ("ADH-ETHANOL", "S1", 14.0, 350, 4000), ("ADH-BUTANOL", "S2", 2.6, 180, 2200),
    ("ADH-ETHANOL", "S3", 0.8, 2200, 14000), ("ADH-BUTANOL", "S1", 21.0, 55, 900),
    ("ADH-ETHANOL", "S2", 6.4, 500, 6000), ("ADH-BUTANOL", "S3", 3.8, 260, 3000),
    ("ADH-ETHANOL", "S1", 1.7, 900, 11000), ("ADH-BUTANOL", "S2", 11.5, 70, 1300),
]


def call(method: str, path: str, body=None) -> tuple[int, object]:
    data = None if body is None else json.dumps(body).encode("utf-8")
    request = urllib.request.Request(BASE + path, data=data, method=method,
                                     headers={"Content-Type": "application/json"})
    try:
        with urllib.request.urlopen(request, timeout=120) as response:
            return response.status, json.loads(response.read() or b"null")
    except urllib.error.HTTPError as error:
        return error.code, json.loads(error.read() or b"null")


def main() -> int:
    _, campaigns = call("GET", "/api/lab/campaigns")
    existing = {item["campaign_id"] for item in campaigns["campaigns"]}
    for campaign, program in (("ADH-BUTANOL", "hda_specialist"), ("ADH-ETHANOL", "hda_specialist")):
        if campaign not in existing:
            status, payload = call("POST", "/api/lab/campaigns",
                                   {"campaign_id": campaign, "program": program,
                                    "note": "走查样例：数字是编的"})
            print("campaign", campaign, status)
    status, _ = call("POST", "/api/lab/campaigns", {"campaign_id": "POOL-LOCKED", "program": "temporal_pool",
                                                    "note": "走查样例：基准锁定"})
    print("campaign POOL-LOCKED", status)
    for index, (campaign, sequence, kcat, km, s_max) in enumerate(ROWS, start=1):
        row = {**BASE_ROW, **SUBSTRATES[campaign],
               "measurement_id": f"seed-{index:02d}", "batch_id": f"batch-{index:02d}",
               "construct_id": f"DEMO-{sequence}", "sequence": SEQUENCES[sequence],
               "kcat": kcat, "km": km, "s_max": s_max}
        document = {"records": [row]}
        status, payload = call("POST", "/api/lab/submit", {
            "campaign_id": campaign, "mode": "fitted",
            "files": [{"name": f"seed-{index:02d}.json", "text": json.dumps(document)}]})
        if status != 201:
            print(index, "FAILED", status, payload)
            continue
        record = payload["records"][0]
        scoring = record["scoring"]
        print(f"{index:2d} {campaign:12s} {sequence} kcat {kcat:6.2f} -> {record['evaluation']['status']:8s}",
              f"pred {scoring.get('prediction_kcat', float('nan')):8.3f}",
              f"ratio {scoring.get('measured_over_predicted', float('nan')):8.3f}",
              f"z {scoring.get('z') if scoring.get('z') is None else round(scoring['z'], 2)}")
    # a locked-benchmark record, and a negative result, for the page to show
    locked = {**BASE_ROW, **SUBSTRATES["ADH-BUTANOL"], "measurement_id": "locked-01",
              "sequence": SEQUENCES["S1"], "kcat": 5.0, "km": 120, "s_max": 1200,
              "measurement_article_doi": "10.1000/example", "publication_date": "2026-01-01",
              "dataset_url": "https://doi.org/10.1000/example", "license": "CC-BY-4.0"}
    status, payload = call("POST", "/api/lab/submit", {
        "campaign_id": "POOL-LOCKED", "mode": "fitted",
        "files": [{"name": "locked.json", "text": json.dumps({"records": [locked]})}]})
    print("locked", status, payload["records"][0]["scoring"]["status"] if status == 201 else payload)
    negative = {**BASE_ROW, **SUBSTRATES["ADH-BUTANOL"], "measurement_id": "neg-01",
                "sequence": SEQUENCES["S2"], "status": "not_detected", "kcat": None,
                "reason": "no detectable activity below 0.05 s^-1", "detection_limit": 0.05}
    status, payload = call("POST", "/api/lab/submit", {
        "campaign_id": "ADH-BUTANOL", "mode": "fitted",
        "files": [{"name": "negative.json", "text": json.dumps({"records": [negative]})}]})
    print("negative", status, payload["records"][0]["scoring"]["status"] if status == 201 else payload)
    status, ledger = call("GET", "/api/lab/ledger")
    print("ledger", status, "n =", ledger["n"], "overall =", ledger["overall"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
