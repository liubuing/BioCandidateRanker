import pytest

from scripts.collect_strenda_complete_index import rows_from_html


def row(index=25, cells=10):
    values = ["Enzyme &amp; protein", "P1", "no", "Plant", "E. coli", "SRN", "doi", "123", "dataset", "Show"]
    return f'<tr data-ri="{index}">' + "".join(f"<td>{v}</td>" for v in values[:cells]) + "</tr>"


def test_ajax_fragment_and_full_table_produce_same_metadata():
    fragment = row()
    full = '<tbody id="form:resultTable_data">' + fragment + "</tbody>"
    result = rows_from_html(full, expected_first=25)
    assert rows_from_html(fragment, fragment=True, expected_first=25) == result
    assert result[0]["protein"] == "Enzyme & protein"
    assert result[0]["dataset_doi"] == "dataset"


def test_wrong_page_offset_or_column_count_fails_instead_of_claiming_completeness():
    with pytest.raises(ValueError, match="positions"):
        rows_from_html(row(), fragment=True, expected_first=50)
    with pytest.raises(ValueError, match="column"):
        rows_from_html(row(cells=9), fragment=True, expected_first=25)


def test_error_document_is_not_treated_as_an_empty_result():
    with pytest.raises(ValueError, match="missing"):
        rows_from_html("<html><body>Service error</body></html>", fragment=True)
