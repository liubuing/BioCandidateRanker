"""Fetch reference sequences only; these are not verified final assay constructs."""
import hashlib
import json
import urllib.parse

from acquire_public_kinetics import OUT, fetch


def main():
    rows = [json.loads(line) for line in (OUT / "brenda-recent-candidates.jsonl").read_text(
        encoding="utf-8").splitlines()]
    accessions = sorted({a for row in rows for p in row["protein_metadata"]
                         for a in p.get("accessions", [])})
    sequences = {}
    errors = []
    for start in range(0, len(accessions), 50):
        query = " OR ".join("accession:" + a for a in accessions[start:start + 50])
        url = "https://rest.uniprot.org/uniprotkb/stream?" + urllib.parse.urlencode({
            "query": query, "format": "fasta"})
        name = f"uniprot-reference-batch-{start // 50}.fasta"
        receipt = fetch(url, name)
        if receipt.get("error"):
            errors.append(receipt)
            continue
        accession = None
        for line in (OUT / name).read_text(encoding="utf-8").splitlines():
            if line.startswith(">"):
                accession = line.split("|")[1]
                if accession not in accessions:
                    raise ValueError("unexpected returned accession")
                sequences[accession] = ""
            elif accession:
                sequences[accession] += line.strip()
    valid = {a: s for a, s in sequences.items() if s and set(s) <= set("ACDEFGHIKLMNPQRSTVWY")}
    fasta = OUT / "reference-queries.fasta"
    fasta.write_text("".join(f">{a}\n{s}\n" for a, s in sorted(valid.items())), encoding="ascii")
    summary = {"requested_accessions": len(accessions), "validated_reference_sequences": len(valid),
               "unresolved_accessions": sorted(set(accessions) - set(valid)), "errors": errors,
               "query_sha256": hashlib.sha256(fasta.read_bytes()).hexdigest(),
               "scope": "Database reference sequences only; no mutations or tags inferred; no admission"}
    (OUT / "reference-sequences.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps({k: v for k, v in summary.items() if k != "errors"}, indent=2))


if __name__ == "__main__":
    main()
