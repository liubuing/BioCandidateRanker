import hashlib
import json
from itertools import product
from pathlib import Path

import pytest

from biocandidate.specialist_intake import audit_intake, fit_kcat

PROTOCOL = Path(__file__).resolve().parents[1] / "configs/10hda_small_model_data_protocol.json"


def _fixture(measurement, split, *, sequence="MAGSLA", locator=None):
    return {
        "schema_version": 1, "measurement_id": measurement,
        "source_dataset": "fixture", "source_locator": locator or measurement,
        "sequence": sequence, "substrate_smiles": "CCCC(=O)O", "reaction": "fixture reaction",
        "assay_conditions": {"ph": 7, "temperature_c": 25, "readout": "fixture", "buffer": "fixture"},
        "split": split, "family_id": f"family-{split}", "campaign_id": f"campaign-{split}",
        "labels": {
            "log10_kcat": {"value": 3, "unit": "s^-1", "evidence": "direct", "provenance": {"fixture": 1}},
            "log10_km": {"value": 1, "unit": "mM", "evidence": "direct", "provenance": {"fixture": 2}},
        },
    }


def _write(path, *rows):
    path.write_text("".join(json.dumps(row) + "\n" for row in rows), encoding="utf-8")
    return path


def test_intake_counts_multiple_labels_as_one_physical_measurement(tmp_path):
    records = _write(tmp_path / "records.jsonl", _fixture("m1", "train"))
    result = audit_intake(PROTOCOL, records)
    assert result["independent_measurements"] == 1
    assert result["counts_by_split"]["train"] == {
        "measurements": 1, "log10_kcat": 1, "log10_km": 1, "log10_kcat_per_km": 0,
    }
    assert not result["ready_for_kcat_fit"]
    with pytest.raises(ValueError, match="protocol_is_draft"):
        fit_kcat(PROTOCOL, records, tmp_path / "no-checkpoint")


@pytest.mark.parametrize(("second", "message"), [
    (_fixture("m2", "test"), "sequence crosses splits"),
    (_fixture("m2", "test", sequence="MAWQCA", locator="m1"), "duplicate physical source row"),
    (dict(_fixture("m2", "test", sequence="MAWQCA"), synthetic=True), "simulated labels"),
])
def test_intake_rejects_rows_that_would_inflate_or_leak_evidence(tmp_path, second, message):
    records = _write(tmp_path / "records.jsonl", _fixture("m1", "train"), second)
    with pytest.raises(ValueError, match=message):
        audit_intake(PROTOCOL, records)


@pytest.mark.parametrize(("side_substrates", "extra_substrate"), [
    (("CCCCCC(=O)O", "CCCCCCCC(=O)O"), "CCCCO"),
    (("CCCCCC(=O)O", "CCCCCCCCO"), "CCCCCCCC(=O)O"),
])
def test_ladder_only_counts_free_acid_and_carboxylate_once(tmp_path, side_substrates, extra_substrate):
    def row(i, smiles):
        return dict(_fixture(f"m{i}", "train"), substrate_smiles=smiles, campaign_id=f"c{i}")

    rows = [row(i, smiles) for i, smiles in enumerate(("CCCC(=O)O", "CCCC(=O)[O-]", *side_substrates))]
    path = _write(tmp_path / "records.jsonl", *rows)
    result = audit_intake(PROTOCOL, path)
    assert result["independent_measurements"] == 4
    assert result["incomplete_ladders"] == ["family-train"]

    _write(path, *rows, row(len(rows), extra_substrate))
    assert audit_intake(PROTOCOL, path)["incomplete_ladders"] == []


def test_fit_uses_frozen_inputs_and_excludes_test_labels(tmp_path):
    checkpoint = tmp_path / "fixture-checkpoint"
    checkpoint.write_bytes(b"fixture checkpoint")
    prior_sha = hashlib.sha256(checkpoint.read_bytes()).hexdigest()
    spec = json.loads(PROTOCOL.read_text(encoding="utf-8"))
    spec["status"] = "frozen"
    spec["data_requirements"].update(direct_measurement_rows_minimum=61, campaigns_minimum=3,
                                     constructs_per_campaign_minimum=2)
    spec["anchor_design"].update(anchor_families_minimum=3)
    spec["anchor_design"]["substrate_ladder"].update(
        substrates_per_family_minimum=1, chain_lengths_minimum=1, chemical_forms_minimum=1,
    )
    suffixes = iter(product("ACDE", repeat=3))
    rows = []
    for split, count in (("train", 40), ("validation", 19), ("test", 2)):
        for _ in range(count):
            row = _fixture(f"m{len(rows)}", split, sequence="MAG" + "".join(next(suffixes)))
            if split != "test":
                row["prior_kcat"] = {"mean": 0.0, "sd": 1.0, "checkpoint_sha256": prior_sha}
            rows.append(row)
    path = tmp_path / "records.jsonl"
    protocol = tmp_path / "protocol.json"

    def bind():
        _write(path, *rows)
        spec["frozen_inputs"] = {"records_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                                 "prior_checkpoint_sha256": prior_sha}
        protocol.write_text(json.dumps(spec), encoding="utf-8")

    bind()
    head, receipt = fit_kcat(protocol, path, checkpoint, sequence_context=False)
    assert receipt["ready_for_kcat_fit"]
    assert receipt["independent_measurements"] == 61
    assert head.family_vocabulary == ["__unknown__", "family-train"]
    rows[-1]["labels"]["log10_kcat"]["value"] = 100
    _write(path, *rows)
    with pytest.raises(ValueError, match="records_not_bound_to_frozen_protocol"):
        fit_kcat(protocol, path, checkpoint)
    bind()
    second, _ = fit_kcat(protocol, path, checkpoint, sequence_context=False)
    head.save(tmp_path / "head-first.json")
    second.save(tmp_path / "head-second.json")
    assert (tmp_path / "head-first.json").read_bytes() == (tmp_path / "head-second.json").read_bytes()
