# SABIO-RK Permission And Sequence Request

To: SABIO-RK team `<sabiork@h-its.org>`

Institutional escalation: HITS `<info@h-its.org>`

Scientific contact if needed: Dr. Ulrike Wittig `<Ulrike.Wittig@h-its.org>`

Subject: Permission and exact-assay-sequence request for governed Km model training

Dear SABIO-RK team,

We are preparing a governed enzyme Km model using direct experimental records with stable
row provenance. A targeted audit confirmed that SABIO-RK exposes the core fields needed for
many records, including stable kinetic-law and reaction IDs, original linear Km values and
units, normalized values, substrates, PubMed citations, UniProt accessions, and some assay
conditions.

Before using any records, we need written clarification and permission for the following
scope:

- internal model training on an attributed SABIO-RK export;
- storage of normalized row-level derived data with stable SABIO-RK IDs;
- generation and storage of model checkpoints, aggregate metrics, and non-row-level
  scientific reports;
- the intended sharing or publication boundaries for normalized data and checkpoints;
- any required attribution, access controls, or non-commercial-use declarations.

We also need a defensible way to identify the exact final assayed amino-acid chain for each
selected entry. A canonical UniProt accession alone cannot resolve recombinant tags,
truncations, mutations, processing, isoforms, or cleavage scars. Does SABIO-RK expose a
construct-level field or source-backed mapping that proves when the canonical UniProt chain
was assayed unchanged? If not, could you recommend a supported export or workflow for
recovering exact construct evidence from the linked source records?

We will not infer missing units or sequences, will not use model predictions as labels, and
will exclude records that cannot be mapped exactly. We can provide our data contract and
audit receipt on request.

Thank you for clarifying the permitted workflow.

Best regards,

`[SENDER NAME]`

`[ORGANIZATION]`

`[CONTACT]`

## Internal Evidence

- Terms: `https://sabiork.h-its.org/ui/terms`.
- Current audit: `artifacts/external/governed-km-sabio-rk/blocker.json`.
- Reproducible acquisition audit: `scripts/acquire_sabio_rk_km.py`.

## 2026-11-12 Update: EC 1.2 Long-Chain Aldehyde Dehydrogenase Priority

A quantitative gap analysis on an independently acquired corpus (CatPred-DB, CC-BY-4.0)
showed aldehyde-dehydrogenase coverage is the binding constraint for fatty-acid modeling:
EC 1.1 dehydrogenase rows number 3,213 with median log10 kcat 1.15, while EC 1.2 rows
number 494 (2.3 percent) with median 0.49, and EC 1.2.1.3 specifically only 38 rows.
Our candidate-ranking use case (medium-chain hydroxy fatty acids in yeast) is blocked on
exactly this class. Within any permitted export, we would prioritize:

- EC 1.2.1.x (aldehyde dehydrogenase) rows on C6-C18 linear aliphatic aldehydes;
- yeast Saccharomyces cerevisiae ALDH/ADH entries (HFD1, ALD2-6, SFA1, ADH1-2) with
  exact construct evidence;
- Km and kcat/Km rows alongside kcat for the same selections.

This priority list does not change the scope questions above; it only orders the rows we
would ask to export once permission is granted.
