from scripts.screen_brenda_public_pilot import screen


def test_recent_annotations_are_not_admissions_or_families():
    data = {"data": {"1.2.3.4": {"reference": {
        "old": {"year": 2022}, "new": {"year": 2024, "pmid": 123}},
        "protein": {}, "turnover_number": [
            {"references": ["old"], "value": "1 {A}"},
            {"references": ["new"], "value": "2.5 {B}"},
            {"references": ["old", "new"], "value": "2-4 {C}"},
            {"references": ["new"], "value": "0 {D}"}]}}}
    rows, report = screen(data)
    assert len(rows) == 3
    assert [r["scalar_positive_value"] for r in rows] == [True, False, False]
    assert rows[1]["all_references_recent"] is False
    assert report["counts"]["recent_ec_classes"] == 1
    assert report["counts"]["recent_reference_groups"] == 1
    assert report["counts"]["newly_admitted_records"] == 0
    assert all(r["admission_status"] == "unreviewed_database_candidate" for r in rows)


def test_missing_reference_or_unknown_year_does_not_pass_temporal_screen():
    rows, _ = screen({"data": {"x": {"reference": {"r": {"year": "2024"}},
                                    "turnover_number": [{"references": ["r"], "value": "1 {A}"},
                                                        {"value": "1 {A}"}]}}})
    assert rows == []
