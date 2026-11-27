from scripts.review_public_database_candidates import citation_status


def test_first_publication_date_controls_temporal_gate():
    reference = {"title": "Measured enzyme kinetics", "year": 2023}
    article = {"title": "Measured enzyme kinetics.", "pubYear": "2023",
               "firstPublicationDate": "2022-12-01"}
    assert citation_status(reference, article)[0] == "before_temporal_cutoff"


def test_wrong_pmid_is_a_citation_conflict_not_a_measurement_exclusion():
    assert citation_status({"title": "Novel enzyme turnover"}, {
        "title": "Unrelated parenteral vehicle biocompatibility", "firstPublicationDate": "1987-09-01"
    })[0] == "citation_identity_conflict"


def test_missing_article_remains_unresolved_and_matching_title_passes_metadata_only():
    reference = {"title": "Kinetics of <i>Rhizobium</i> enzyme"}
    assert citation_status(reference, {})[0] == "citation_unresolved"
    assert citation_status(reference, {"title": "Kinetics of Rhizobium enzyme.",
                                       "firstPublicationDate": "2024-02-22"})[0] == "primary_evidence_review_pending"
