import csv
import hashlib
import json
import xml.etree.ElementTree as ET

import pytest

from scripts.curate_strenda_batch2 import saturation_status, validate_parameter
from scripts.finalize_public_admissions import finalize
from scripts.public_kinetics_source_guard import guard_source_destination


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_new_source_curator_cannot_replace_inherited_record_ids(tmp_path):
    table = tmp_path / "candidate_records.csv"
    table.write_bytes(b"candidate_id\r\nold-001\r\nold-002\r\n")
    original = table.read_bytes()
    with pytest.raises(ValueError, match="source already contains other records"):
        guard_source_destination(tmp_path, {"new-one"})
    assert table.read_bytes() == original
    guard_source_destination(tmp_path, {"old-001", "old-002"})


@pytest.mark.parametrize("register_name", [
    "configs/public_kinetics_admissions.json",
    "artifacts/external/pool-quality-register-20261005/records.json",
])
def test_finalized_source_cannot_be_rewritten_even_with_identical_ids(tmp_path, register_name):
    source = tmp_path / "artifacts/external/temporal-absolute-kinetics/frozen"
    source.mkdir(parents=True)
    table = source / "candidate_records.csv"
    table.write_bytes(b"candidate_id,kcat_s-1\nfrozen-001,2.2\n")
    register = tmp_path / register_name
    register.parent.mkdir(parents=True, exist_ok=True)
    records = [{"source_id": "frozen", "candidate_id": "frozen-001"}]
    register.write_text(json.dumps({"records": records} if register_name.startswith("configs/") else records))
    original = table.read_bytes(), register.read_bytes()
    with pytest.raises(ValueError, match="already finalized"):
        guard_source_destination(source, {"frozen-001"})
    assert (table.read_bytes(), register.read_bytes()) == original


def test_staged_source_can_be_built_while_other_sources_are_finalized(tmp_path):
    source = tmp_path / "artifacts/external/temporal-absolute-kinetics/new"
    source.mkdir(parents=True)
    table = source / "candidate_records.csv"
    table.write_text("candidate_id\nnew-one\n")
    register = tmp_path / "configs/public_kinetics_admissions.json"
    register.parent.mkdir(parents=True)
    register.write_text(json.dumps({"records": [{"source_id": "other"}]}))
    guard_source_destination(source, {"new-one"})


def setup_case(root):
    source = root / 'artifacts/external/temporal-absolute-kinetics/new'
    source.mkdir(parents=True)
    csv_path = source / 'candidate_records.csv'
    csv_path.write_text('candidate_id,article_doi,kcat_s-1,status_at_normalization\n'
                        'two,doi,2,accepted_homology_cold_pool\n')
    (source/'homology-audit.json').write_text(json.dumps({'candidate_records':{'count':1,'sha256':sha(csv_path)},'accepted_records':1}))
    output = root/'audit'
    output.mkdir()
    mapping = output/'global-accepted-mapping.csv'
    with mapping.open('w',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=['source_id','candidate_id','retained_after_family_cap'])
        writer.writeheader()
        writer.writerows([{'source_id':'old','candidate_id':'one','retained_after_family_cap':'True'},
                          {'source_id':'new','candidate_id':'two','retained_after_family_cap':'True'}])
    audit={'sources':[{'blockers':[]}],'mmseqs':{'observed_version':'5d152c612b6ad2a56f657b7a02c127eceaea2a75'},
        'artifacts':{'mapping_manifest_sha256':sha(mapping)},'counts':{'records_after_global_family_cap':2,
             'global_families':2,'substrates_after_global_family_cap':2}}
    (output/'readiness-audit.json').write_text(json.dumps(audit))
    config=root/'configs'
    config.mkdir()
    (config/'public_kinetics_admissions.json').write_text(json.dumps({'records':[{'source_id':'old','candidate_id':'one'}],
        'global_readiness_audit_sha256':'old','current':{'records':1}}))
    (config/'external_data_blockers.json').write_text(json.dumps({'workstreams':[{'id':'absolute_kinetics_expansion',
        'current':{'records':1,'global_families':1,'unique_substrates':1}}]}))
    (root/'artifacts/external/public-database-pilot-20261118').mkdir(parents=True)
    return output,csv_path


def test_appending_admission_preserves_old_records_and_rerun_does_not_duplicate(tmp_path):
    output,_=setup_case(tmp_path)
    receipt=tmp_path/'receipt.json'
    result=finalize(tmp_path,output,['new'],receipt)
    assert result['newly_admitted_records']==1 and result['current']['records']==2
    journal=tmp_path/'configs/public_kinetics_admissions.json'
    before=journal.read_bytes()
    original_receipt=receipt.read_bytes()
    second=finalize(tmp_path,output,['new'],receipt)
    assert second['already_recorded'] is True
    assert journal.read_bytes()==before and receipt.read_bytes()==original_receipt
    assert len(json.loads(journal.read_text())['records'])==2


def test_changed_source_value_fails_before_admission_journal_mutation(tmp_path):
    output,table=setup_case(tmp_path)
    journal=tmp_path/'configs/public_kinetics_admissions.json'
    before=journal.read_bytes()
    table.write_text(table.read_text().replace('two,doi,2,','two,doi,9,'))
    with pytest.raises(ValueError,match='differs'):
        finalize(tmp_path,output,['new'],tmp_path/'receipt.json')
    assert journal.read_bytes()==before


def test_low_substrate_coverage_does_not_become_qualified_from_finite_kcat():
    assert saturation_status(31.41,17.6).startswith('excluded_')
    assert saturation_status(31.41,11.33).startswith('excluded_')
    assert saturation_status(31.41,6.01)=='source_qualified'


def test_conflicting_xml_kcat_nodes_stop_instead_of_double_counting():
    p=ET.fromstring('<kineticParameter><value name="kcat" value="2" unit="s-1"/>'
                   '<value name="kcat" value="3" unit="s-1"/></kineticParameter>')
    with pytest.raises(ValueError,match='conflicting'):
        validate_parameter(p)
