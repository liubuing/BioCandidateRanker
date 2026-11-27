"""Stage recent-looking paper-linked candidates; AI/database review flags never authorize admission."""
import gzip
import hashlib
import json
import math
import re
from collections import Counter
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "artifacts/external/public-database-pilot-20261118"


def main():
    path = OUT / "catlog-full-20261119.jsonl.gz"
    rows, pmids, sequences = [], set(), {}
    counts = Counter()
    with gzip.open(path,"rt",encoding="utf-8") as handle:
        for line in handle:
            r = json.loads(line)
            counts['all_records'] += 1
            value = r.get('kcat')
            if not isinstance(value,(int,float)) or isinstance(value,bool) or not math.isfinite(value) or value <= 0:
                continue
            p = {str(v) for v in [r.get('pubmed_id')] + r.get('supporting_pmids',[]) if v and str(v).isdigit()}
            dois = {v for v in [r.get('doi')] + r.get('supporting_dois',[]) if isinstance(v,str) and v}
            # Priority heuristic only. Actual first-publication metadata is required later.
            if not any(int(v)>=36000000 for v in p) and not any(re.search(r'202[3-6]|(?:\.|/)2[3-6][a-z]',v.lower()) for v in dois):
                continue
            counts['heuristic_recent_positive_kcat'] += 1
            sequence = r.get('sequence') or ''
            if not sequence or set(sequence)-set('ACDEFGHIKLMNPQRSTVWY'):
                continue
            seqid = 'catlog-ref-'+hashlib.sha256(sequence.encode()).hexdigest()[:20]
            sequences[seqid] = sequence
            pmids.update(p)
            rows.append({**r, 'reference_sequence_id':seqid, 'screen_status':'discovery_only_actual_date_construct_and_primary_values_unverified'})
    with (OUT/'catlog-priority-discovery.jsonl').open('w',encoding='utf-8') as handle:
        for row in rows:handle.write(json.dumps(row,ensure_ascii=False)+'\n')
    (OUT/'catlog-reference-queries.fasta').write_text(''.join(f'>{k}\n{v}\n' for k,v in sorted(sequences.items())),encoding='ascii')
    result={'source_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'counts':dict(counts),'staged_rows':len(rows),
            'unique_reference_sequences':len(sequences),'pmids':sorted(pmids),'newly_admitted_records':0,
            'claim_boundary':'Recent-looking heuristic and source metadata only; imported confidence/review flags are not evidence of eligibility'}
    (OUT/'catlog-discovery-screen.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(json.dumps({k:v for k,v in result.items() if k!='pmids'},indent=2))


if __name__=='__main__':main()
