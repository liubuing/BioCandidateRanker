"""Discovery fragments need evidence, including when the whole reference has a hit."""
from scripts.audit_catlog_reference_fragments import audit_rows, sequence_id


def test_domain_is_flagged_for_review_without_automatic_exclusion():
    reference = "ACDEFGHIKLMNPQRSTVWY"
    row = {"record_key": "domain", "sequence": reference[4:14], "wild_type_sequence": reference}
    ref_id = sequence_id(reference)
    hits = {ref_id: [{"target": "development-example", "identity": .6}]}
    result = audit_rows([row], {ref_id}, hits)
    assert result[0]["full_reference_screen"] == "reference_homology_hit"
    assert result[0]["disposition"] == "construct_reconciliation_required_not_automatic_exclusion"
    assert row["sequence"] == reference[4:14]


def test_unsearched_reference_is_not_reported_as_no_hit():
    reference = "ACDEFGHIKLMNPQRSTVWY"
    row = {"record_key": "fragment", "sequence": reference[:4], "wild_type_sequence": reference}
    assert audit_rows([row], set(), {})[0]["full_reference_screen"] == "reference_not_screened"
    assert audit_rows([row], {sequence_id(reference)}, {})[0]["full_reference_screen"] == "reference_no_hit"


def test_full_sequences_and_nonmatching_variants_are_not_fragment_claims():
    reference = "ACDEFGHIKLMNPQRSTVWY"
    rows = [{"record_key": "full", "sequence": reference, "wild_type_sequence": reference},
            {"record_key": "variant", "sequence": "YYYY", "wild_type_sequence": reference},
            {"record_key": "unknown", "sequence": "ACDE"}]
    assert audit_rows(rows, set(), {}) == []
