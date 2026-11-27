import xml.etree.ElementTree as ET

import pytest

from scripts.stage_pat1_primary_tables import stage


def fixture(unit="min−1"):
    tables = []
    for i in range(1, 5):
        tables.append(f"""<table-wrap id="tbl{i}"><table>
        <thead><tr><th>Protein</th><th>KM</th><th>kcat ({unit})</th></tr></thead>
        <tbody><tr><td>WT</td><td>1</td><td>60 ± 6</td></tr>
        <tr><td>Other</td><td>2</td><td>120 ± 12</td></tr></tbody>
        </table></table-wrap>""")
    return ET.fromstring("<article>" + "".join(tables) + "</article>")


def test_primary_units_and_error_are_converted_and_source_cells_retained():
    rows, reused = stage(fixture())
    assert rows[0]["kcat_s-1"] == 1
    assert rows[0]["kcat_error_SE_s-1"] == 0.1
    assert rows[0]["source_value"] == 60
    assert rows[0]["source_cell"] == "tbl1/tbody/tr[1]/td[3]"
    assert len(rows) == 6 and len(reused) == 2
    assert {r["reuses"] for r in reused} == {
        "tbl1/tbody/tr[1]/td[3]", "tbl2/tbody/tr[1]/td[3]"}
    assert all(not r["admitted"] and r["unresolved"] for r in rows)


def test_changed_units_stop_before_silent_double_conversion():
    with pytest.raises(ValueError, match="unit"):
        stage(fixture("s−1"))


def test_missing_table_stops_partial_extraction():
    root = fixture()
    root.remove(root[-1])
    with pytest.raises(ValueError, match="missing primary table"):
        stage(root)


def test_changed_reused_row_is_not_silently_discarded():
    root = fixture()
    root.find(".//table-wrap[@id='tbl3']//tbody/tr/td[3]").text = "180 ± 6"
    with pytest.raises(ValueError, match="reused WT"):
        stage(root)
