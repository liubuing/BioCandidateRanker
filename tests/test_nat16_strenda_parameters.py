import xml.etree.ElementTree as ET

import pytest

from scripts.audit_nat16_strenda import kcat_nodes


def document(second_value="36.5", unit="s-1"):
    return ET.fromstring(f'''<experiment><datasets><dataset name="one fit">
      <resultSet><kineticParameter substanceId="His">
      <value name="kcat" value="36.5" se="4.6" unit="{unit}"/>
      <value name="kcat" value="{second_value}" se="4.6" unit="{unit}"/>
      </kineticParameter></resultSet></dataset></datasets></experiment>''')


def test_repeated_xml_values_do_not_become_independent_measurements():
    rows, duplicates = kcat_nodes(document())
    assert len(rows) == 1 and duplicates == 1
    assert rows[0]["substance_id"] == "His"
    assert rows[0]["source_error_attribute"] == "se"


def test_conflicting_repeated_nodes_cannot_be_averaged_or_silently_dropped():
    with pytest.raises(ValueError, match="conflicting"):
        kcat_nodes(document("8.91"))


def test_unit_change_requires_explicit_normalization():
    with pytest.raises(ValueError, match="unit"):
        kcat_nodes(document(unit="min-1"))
