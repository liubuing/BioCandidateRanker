"""Resolve dates and source groups for public discovery candidates; no automatic admission."""
import json
import urllib.parse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor

from acquire_public_kinetics import OUT, ROOT, fetch


def batch(entry):
    offset, pmids = entry
    query = '('+' OR '.join('EXT_ID:'+p for p in pmids)+') AND SRC:MED'
    url = 'https://www.ebi.ac.uk/europepmc/webservices/rest/search?'+urllib.parse.urlencode({
        'query':query,'format':'json','pageSize':1000,'resultType':'core'})
    name = f'catlog-publication-batch-{offset}.json'
    receipt = fetch(url,name)
    if receipt.get('error'):
        return [],receipt
    return json.loads((OUT/name).read_text(encoding='utf-8'))['resultList']['result'],None


def main():
    screen = json.loads((OUT/'catlog-discovery-screen.json').read_text())
    pmids = screen['pmids']
    jobs = [(i//100,pmids[i:i+100]) for i in range(0,len(pmids),100)]
    articles,errors = {},[]
    with ThreadPoolExecutor(max_workers=3) as pool:
        for rows,error in pool.map(batch,jobs):
            if error:errors.append(error)
            articles.update({str(row['id']):row for row in rows})
    hits = {line.split('\t')[0] for line in (OUT/'catlog-reference-hits.tsv').read_text().splitlines() if line}
    existing = json.loads((ROOT/'artifacts/external/pool-quality-register-20261005/records.json').read_text())
    existing += json.loads((ROOT/'configs/public_kinetics_admissions.json').read_text())['records']
    known_dois = {r['article_doi'].lower() for r in existing}
    reviewed_pmcids = {r['pmcid'] for r in json.loads((OUT/'source-review.json').read_text(encoding='utf-8'))['source_reviews']}
    grouped = defaultdict(list)
    dispositions = Counter()
    staged = []
    with (OUT/'catlog-priority-discovery.jsonl').open(encoding='utf-8') as handle:
        for line in handle:
            r=json.loads(line)
            if r['reference_sequence_id'] in hits:
                dispositions['reference_homology_hit']+=1;continue
            ids={str(v) for v in [r.get('pubmed_id')]+r.get('supporting_pmids',[]) if v and str(v).isdigit()}
            if len(ids)!=1:
                dispositions['missing_or_multiple_primary_pmids']+=1;continue
            pmid=next(iter(ids));a=articles.get(pmid,{})
            date=a.get('firstPublicationDate')
            if not date:
                dispositions['publication_date_unresolved']+=1;continue
            if date<'2023-01-01' or date>'2026-11-19':
                dispositions['outside_publication_window']+=1;continue
            doi=a.get('doi','').lower()
            if doi in known_dois or a.get('pmcid') in reviewed_pmcids:
                dispositions['already_admitted_or_reviewed_source']+=1;continue
            entry={**r,'resolved_pmid':pmid,'resolved_doi':doi,'first_publication_date':date,
                   'resolved_pmcid':a.get('pmcid'),'resolved_title':a.get('title'),
                   'screen_status':'priority_primary_review_exact_assay_construct_and_measurement_unverified'}
            staged.append(entry);grouped[pmid].append(entry)
            dispositions['priority_primary_review']+=1
    with (OUT/'catlog-no-hit-recent-candidates.jsonl').open('w',encoding='utf-8') as handle:
        for r in staged:handle.write(json.dumps(r,ensure_ascii=False)+'\n')
    groups=[]
    for pmid,rows in grouped.items():
        r=rows[0]
        groups.append({'pmid':pmid,'doi':r['resolved_doi'],'pmcid':r['resolved_pmcid'],'title':r['resolved_title'],
            'first_publication_date':r['first_publication_date'],'candidate_annotations':len(rows),
            'organisms':sorted({str(v.get('organism')) for v in rows}),
            'record_keys':[v['record_key'] for v in rows]})
    groups.sort(key=lambda r:(-r['candidate_annotations'],r['pmid']))
    result={'resolved_pmids':len(articles),'requested_pmids':len(pmids),'errors':errors,'dispositions':dict(dispositions),
            'source_groups':groups,'newly_admitted_records':0,
            'scope':'Discovery triage only. Reference no-hit and external AI confidence flags do not establish exact constructs or direct labels.'}
    (OUT/'catlog-primary-review-queue.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps({k:v for k,v in result.items() if k not in ['source_groups','errors']},indent=2))


if __name__=='__main__':main()
