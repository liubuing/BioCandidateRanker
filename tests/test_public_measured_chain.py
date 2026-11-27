"""Reject construct mistakes that would attach experimental labels to the wrong chain."""
import sys
from pathlib import Path

import pytest
from Bio.SeqUtils.ProtParam import ProteinAnalysis

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from curate_metallo_public_kinetics import validated_chain
from curate_riff_public_kinetics import validated_variant


def construct():
    expressed = "MSG" + "AAAA" + "GSAWSHPQFEK"
    codons = {"M": "ATG", "S": "TCT", "G": "GGT", "A": "GCT", "W": "TGG", "H": "CAT",
              "P": "CCT", "Q": "CAA", "F": "TTT", "E": "GAA", "K": "AAA"}
    dna = "".join(codons[aa] for aa in expressed) + "TAA"
    return dna, expressed


def test_mass_confirmed_initiator_removal():
    dna, expressed = construct()
    observed = ProteinAnalysis(expressed[1:]).molecular_weight()
    sequence, mass = validated_chain(dna, "AAAA", expressed, observed)
    assert sequence == expressed[1:]
    assert mass == observed


def test_a_silent_sequence_substitution_cannot_reuse_the_label():
    dna, expressed = construct()
    with pytest.raises(ValueError, match="DNA"):
        validated_chain(dna.replace("GCT", "GTT", 1), "AAAA", expressed, 1)


def test_retaining_the_processed_methionine_fails_mass_evidence():
    dna, expressed = construct()
    with pytest.raises(ValueError, match="ESI-MS"):
        validated_chain(dna, "AAAA", expressed, ProteinAnalysis(expressed).molecular_weight())


def test_variant_numbering_cannot_be_silently_repaired():
    with pytest.raises(ValueError, match="reference residue"):
        validated_variant("ADAA", "Y2F", "GCTtttGCTGCT")


def test_source_primer_must_encode_the_reported_substitution():
    with pytest.raises(ValueError, match="codon"):
        validated_variant("AYAA", "Y2F", "GCTgcgGCTGCT")
    assert validated_variant("AYAA", "Y2F", "GCTtttGCTGCT") == "AFAA"


def test_matching_mutation_codon_in_wrong_construct_is_rejected():
    with pytest.raises(ValueError, match="does not match"):
        validated_variant("AYAA", "Y2F", "GGTtttGGTGGT")
