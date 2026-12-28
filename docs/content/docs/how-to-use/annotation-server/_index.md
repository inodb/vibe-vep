---
title: Annotation Server
weight: 7
aliases:
  - /docs/annotation-server/
---

# Annotation Server

`vibe-vep serve` answers the Genome Nexus API directly, so anything built
against Genome Nexus — the [annotation
pipeline](https://github.com/genome-nexus/genome-nexus-annotation-pipeline),
cBioPortal's mutation mapper, your own scripts — can be pointed at it by base
URL alone. There is no Genome Nexus service and no MongoDB behind it: one Go
process holds the transcript cache and the reference tables in memory.

This page is the whole path: install it, build its data, run it, point an
existing client at it, and see what comes back.

## Installing

| | |
|---|---|
| **Go** | 1.24 or newer |
| **CGO** | Required, so you need a C toolchain (`gcc` or `clang`). The SQLite and DuckDB drivers are cgo. A `CGO_ENABLED=0` build will not link. |
| **OS** | Linux and macOS are what we build and test on |

```bash
go install github.com/inodb/vibe-vep/cmd/vibe-vep@latest
```

Or from source, which is what you want if you plan to run the comparison
tests:

```bash
git clone https://github.com/inodb/vibe-vep.git
cd vibe-vep
go build -o vibe-vep ./cmd/vibe-vep
./vibe-vep version
```

## Building the data

Three commands, in order. `download` fetches raw files into
`~/.vibe-vep/<assembly>/raw/`, `prepare` turns them into the indexes the
server memory-maps, and `serve` runs it:

```bash
vibe-vep download --assembly GRCh37    # fetch reference data
vibe-vep prepare  --assembly GRCh37    # build the cache and indexes
vibe-vep serve    --assembly GRCh37 --port 38080
```

Override the data root with `$VIBE_VEP_DATA_DIR` if `~/.vibe-vep` is on a
small volume. It needs to hold both the raw downloads and the indexes built
from them.

### What each source costs, and what it buys

Measured on GRCh37, on a build with every source enabled. "Index" is what
`prepare` writes; the raw download is kept as well.

| Source | Default | Raw | Index | What you lose without it |
|---|---|---|---|---|
| GENCODE GTF + transcript FASTA | on | 63 MB | `transcripts.gob` 259 MB | Everything. This is the annotator. |
| Genome FASTA | on | 767 MB | `genome_reference.bin` 738 MB | `/nucleotide_context`, and reference-allele checks |
| Canonical transcripts per HGNC | on | 22 MB | — | The transcript a variant is reported on, and the gene's symbol and Entrez id. Falls back to Ensembl's canonical flags, which for a cancer panel is usually the wrong transcript. |
| Ensembl transcript records | on | 26 MB | `ensembl_transcripts.sqlite` 336 MB | CCDS and RefSeq accessions, exon ids, Pfam ranges on the `/ensembl` endpoints |
| Cancer Hotspots | on | 1.4 MB | — | `/cancer_hotspots`, `fields=hotspots` |
| Pfam | on | 13 MB | — | `/pfam/domain`, domain ranges |
| PTM | on | 18 MB | — | `/ptm/experimental`, `fields=ptms` |
| OncoKB gene list | ships in repo | 0.2 MB | — | Which gene a variant falling in two of them is reported against |
| reVUE | on | 0.4 MB | — | Published effects that overrule the predicted one |
| ClinVar | opt-in | 191 MB | in `genomic_annotations.sqlite` | `fields=clinvar` |
| AlphaMissense | opt-in | 594 MB | in `genomic_annotations.sqlite` | `alphaMissense` on each consequence |
| SIFT + PolyPhen | opt-in | 3.7 GB | `ensembl_sift_polyphen.sqlite` 2.2 GB | `siftScore`, `polyphenScore` and their predictions |
| SIGNAL mutations | opt-in | 34 MB | `signal_mutations.sqlite` 155 MB | The three `/signal/mutation` endpoints |

**Totals for GRCh37 with everything on: 5.4 GB raw, 7.6 GB of indexes, 13 GB
in all.** A minimal install — no ClinVar, AlphaMissense, SIFT/PolyPhen or
SIGNAL — is roughly 900 MB raw and 1.3 GB of index. GRCh38 is similar except
SIFT/PolyPhen, which is 5.6 GB raw there.

`prepare` is the slow step, and SIFT/PolyPhen dominates it: that one source
is 3.7 GB of gzipped dumps to read and 220,061 prediction matrices to index.
Without it, prepare is a matter of minutes. It is incremental, so a rerun only
rebuilds what changed.

### Turning the optional sources on

Config lives in `~/.vibe-vep.yaml`, and every key can also be set from the
command line or as a `VIBE_VEP_`-prefixed environment variable:

```bash
vibe-vep config set annotations.clinvar true
vibe-vep config set annotations.alphamissense true
vibe-vep config set annotations.sift true
vibe-vep config set annotations.polyphen true
vibe-vep config set annotations.signal true
vibe-vep download --assembly GRCh37    # fetches what you just enabled
vibe-vep prepare  --assembly GRCh37
```

```yaml
assembly: GRCh37
annotations:
  clinvar: true
  alphamissense: true
  sift: true
  polyphen: true
  signal: true
```

Two details worth knowing. The config flag gates the **download**, not the
read: at startup the server opens any index it finds and logs what it loaded,
so an index built once keeps being served whether or not the flag is still
set. And a source that is missing is never an error — the endpoint answers
empty, exactly as a Genome Nexus deployment does when that collection was
never imported.

Check what actually loaded:

```bash
vibe-vep version                    # sources and their versions
vibe-vep version --maf-columns      # the full column mapping
```

**Keep the raw files.** `prepare` rebuilds from them whenever an index looks
out of date. Deleting a raw file after its index exists means the next rebuild
has nothing to read: it fails loudly rather than leaving an empty index
behind, but you are then waiting on a re-download.

## Running it

```bash
vibe-vep serve --assembly GRCh37 --port 38080
```

Measured on the GRCh37 build above, with SIFT/PolyPhen loaded:

| | |
|---|---|
| **Startup** | ~70 seconds, most of it preloading 220,061 SIFT/PolyPhen matrices. Without that source it is a few seconds. |
| **Memory** | 2.85 GB resident, 7.6 GB virtual. The indexes are memory-mapped, so most of that is page cache the kernel can reclaim; the transcript cache is the part that is really on the heap. |
| **Network** | None at request time, except the `my_variant_info` and `oncokb` fields. `download` is the only command that needs the internet. |
| **Limits** | Request bodies are capped at 32 MB (413 over that). Responses are gzipped for clients that ask. |

**`serve` binds `127.0.0.1` by default.** There is no authentication in front
of it, so serving a network is something you opt into rather than something
that happens because you ran it to try it out:

```bash
vibe-vep serve --assembly GRCh37 --port 38080 --host 0.0.0.0
```

Put a reverse proxy in front if the network is one you do not control. The
container images already pass `--host=0.0.0.0`, since inside a namespace the
published port is decided by `-p` rather than by the binary.

A server with a single assembly answers at the root, the way a Genome Nexus
deployment does:

```bash
curl "http://localhost:38080/annotation/genomic/7,140453136,140453136,A,T?isoformOverrideSource=mskcc"
curl "http://localhost:38080/version"
curl "http://localhost:38080/health"
```

Load more than one assembly and each is addressed by name instead, since there
is no longer one obvious answer:

```bash
vibe-vep serve --assembly GRCh37,GRCh38 --port 38080
curl "http://localhost:38080/genome-nexus/grch38/annotation/genomic/7,140753336,140753336,A,T"
```

Watch the startup log: it names every source it found, with counts. That is
the fastest way to tell a missing index from a wrong answer.

```
loaded cancer hotspots    {"transcripts": 686, "hotspots": 4613}
loaded signal mutations   {"mutations": 114351}
loaded isoform overrides  {"mskcc": 40547, "uniprot": 40547, ...}
loaded reVUE catalogue    {"effects": 125}
annotation sources loaded {"sources": ["genomic_index", "hotspots", "ensembl_predictions"]}
```

## Replacing the public Genome Nexus API

The public service is `https://www.genomenexus.org` for GRCh38 and
`https://grch37.genomenexus.org` for GRCh37. In every client below, that base
URL is the only thing that changes — paths, query parameters and response
shapes are the same.

### The annotation pipeline

`genome-nexus-annotation-pipeline` reads `genomenexus.base` from its
`application.properties`:

```properties
genomenexus.base=http://localhost:38080
genomenexus.isoform_query_parameter=isoformOverrideSource
genomenexus.enrichment_fields=annotation_summary
chunk=600
```

Or set it per run, without touching the file:

```bash
GENOMENEXUS_BASE=http://localhost:38080 \
  java -jar annotationPipeline.jar \
    --filename input.maf --output-filename annotated.maf \
    --isoform-override mskcc --mode extended
```

Both `--mode extended` and the default work. `chunk` is how many variants go
in one POST; 600 is comfortable.

### cBioPortal

Point the portal's Genome Nexus URL at the server. The mutation mapper calls
only `/annotation` (GET and POST) and `/version`, all of which are served.

### Your own clients

The generated clients — `genome-nexus-java-api-client`, the TypeScript client
the frontend uses — take a base URL in their constructor. Nothing else needs
to change.

```python
import requests
r = requests.post(
    "http://localhost:38080/annotation",
    params={"isoformOverrideSource": "mskcc", "fields": "annotation_summary,hotspots"},
    json=["7:g.140453136A>T", "12:g.25398285C>A"],
)
```

### Before you switch

Two things decide whether this is a drop-in replacement for your use:

1. **Does your client call an endpoint that is served?** See the coverage
   table below. 37 of the 47 routes are; the ten that are not are named, with
   the reason.
2. **Does it ask for a `fields=` value that is honoured?** Seven of the nine
   are. `mutation_assessor` and `oncokb` are not, and the public Genome Nexus
   answers `null` for Mutation Assessor anyway.

What differs even where the endpoint is served: `colocatedVariants` is empty
unless you build the dbSNP index, and the two search endpoints are absent
rather than partial. Everything else in the response is compared field by
field against a Genome Nexus deployment — see [Validation](../../validation/).

## What the responses look like

Real responses from a GRCh37 server, trimmed only where noted. BRAF V600E is
`7:g.140453136A>T`.

### `/annotation/genomic/{chr,start,end,ref,alt}`

The default shape: one object per variant, with every overlapping transcript.

```bash
curl "http://localhost:38080/annotation/genomic/7,140453136,140453136,A,T?isoformOverrideSource=mskcc"
```

```json
{
  "variant": "7:g.140453136A>T",
  "originalVariantQuery": "7,140453136,140453136,A,T",
  "hgvsg": "7:g.140453136A>T",
  "id": "7:g.140453136A>T",
  "assembly_name": "GRCh37",
  "seq_region_name": "7",
  "start": 140453136,
  "end": 140453136,
  "allele_string": "A/T",
  "strand": 1,
  "most_severe_consequence": "missense_variant",
  "transcript_consequences": [
    {
      "transcript_id": "ENST00000288602",
      "gene_symbol": "BRAF",
      "gene_id": "ENSG00000157764",
      "hgnc_id": "1097",
      "protein_id": "ENSP00000288602",
      "consequence_terms": ["missense_variant"],
      "variant_allele": "T",
      "amino_acids": "V/E",
      "codons": "gTg/gAg",
      "protein_start": 600,
      "protein_end": 600,
      "hgvsp": "ENSP00000288602.6:p.Val600Glu",
      "hgvsc": "ENST00000288602.6:c.1799T>A",
      "hgvsg": "7:g.140453136A>T",
      "exon": "15/18",
      "biotype": "protein_coding",
      "refseq_transcript_ids": ["NM_004333.4"],
      "canonical": "1",
      "sift_score": 0,
      "sift_prediction": "deleterious",
      "polyphen_score": 0.963,
      "polyphen_prediction": "probably_damaging",
      "alphaMissense": { "score": 0.9927, "pathogenicity": "pathogenic" }
    }
  ],
  "successfully_annotated": true
}
```

BRAF V600E reaches four transcripts; one is shown. `sift_*`, `polyphen_*` and
`alphaMissense` appear only when those sources are built.

### `fields=` adds one key per value asked for

```bash
curl "http://localhost:38080/annotation/genomic/7,140453136,140453136,A,T?fields=annotation_summary,hotspots,clinvar,nucleotide_context"
```

The response above gains `annotation_summary`, `hotspots`, `clinvar` and
`nucleotide_context` at the top level. Each wraps its payload in Genome
Nexus's `license` / `annotation` envelope:

```json
{
  "hotspots": {
    "license": "https://opendatacommons.org/licenses/odbl/1.0/",
    "annotation": [
      [
        { "hugoSymbol": "BRAF", "transcriptId": "ENST00000288602",
          "residue": "V600", "version": "v2", "type": "single residue",
          "tumorCount": 897, "missenseCount": 897, "truncatingCount": 0,
          "inframeCount": 0, "spliceCount": 0 },
        { "hugoSymbol": "BRAF", "transcriptId": "ENST00000288602",
          "residue": "V600", "version": "v2", "type": "3d",
          "tumorCount": 545 }
      ],
      [], [], []
    ]
  },
  "nucleotide_context": {
    "license": null,
    "annotation": {
      "query": "7:140453135..140453137:1",
      "molecule": "dna",
      "id": "chromosome:GRCh37:7:140453135:140453137:1",
      "seq": "CAC",
      "hgvs": "7:g.140453136A>T"
    }
  }
}
```

The `hotspots.annotation` array has one entry per transcript consequence, in
the same order, which is why three of the four are empty here.

### `/annotation/summary/{variant}`

The flattened, MAF-shaped view — this is what the annotation pipeline reads.

```json
{
  "variant": "7:g.140453136A>T",
  "genomicLocation": {
    "chromosome": "7", "start": 140453136, "end": 140453136,
    "referenceAllele": "A", "variantAllele": "T"
  },
  "strandSign": "+",
  "variantType": "SNP",
  "assemblyName": "GRCh37",
  "canonicalTranscriptId": "ENST00000288602",
  "transcriptConsequenceSummary": {
    "transcriptId": "ENST00000288602",
    "codonChange": "gTg/gAg",
    "aminoAcids": "V/E",
    "aminoAcidRef": "V",
    "aminoAcidAlt": "E",
    "entrezGeneId": "673",
    "hugoGeneSymbol": "BRAF",
    "hgvspShort": "p.V600E",
    "hgvsp": "p.Val600Glu",
    "hgvsc": "ENST00000288602.6:c.1799T>A",
    "consequenceTerms": "missense_variant",
    "variantClassification": "Missense_Mutation",
    "exon": "15/18",
    "refSeq": "NM_004333.4",
    "proteinPosition": { "start": 600, "end": 600 },
    "polyphenScore": 0.963,
    "polyphenPrediction": "probably_damaging",
    "siftScore": 0,
    "siftPrediction": "deleterious",
    "alphaMissense": { "score": 0.9927, "pathogenicity": "pathogenic" },
    "uniprotId": "P15056"
  },
  "transcriptConsequenceSummaries": [ "...one per transcript..." ]
}
```

### POST, for a batch

Every GET endpoint has a POST form taking a JSON array. The result is an
array in the same order.

```bash
curl -H 'Content-Type: application/json' \
  -d '["7:g.140453136A>T","12:g.25398285C>A"]' \
  "http://localhost:38080/annotation?isoformOverrideSource=mskcc&fields=annotation_summary"
```

```
7:g.140453136A>T  ->  BRAF  p.V600E  Missense_Mutation
12:g.25398285C>A  ->  KRAS  p.G12C   Missense_Mutation
```

### `/nucleotide_context/{variant}`

The base and its two neighbours, read from the genome FASTA. Substitutions
only — anything else is refused, as upstream does.

```json
{
  "query": "7:140453135..140453137:1",
  "molecule": "dna",
  "id": "chromosome:GRCh37:7:140453135:140453137:1",
  "seq": "CAC",
  "hgvs": "7:g.140453136A>T"
}
```

### `/cancer_hotspots/genomic/{chr,start,end,ref,alt}`

A bare array, no envelope:

```json
[
  { "hugoSymbol": "BRAF", "transcriptId": "ENST00000288602",
    "transcriptIdVersion": "6", "residue": "V600", "version": "v2",
    "type": "single residue", "tumorCount": 897, "missenseCount": 897,
    "truncatingCount": 0, "inframeCount": 0, "spliceCount": 0 },
  { "hugoSymbol": "BRAF", "transcriptId": "ENST00000288602",
    "transcriptIdVersion": "6", "residue": "V600", "version": "v2",
    "type": "3d", "tumorCount": 545 }
]
```

### `/ensembl/canonical-transcript/hgnc/{symbol}`

```json
{
  "transcriptId": "ENST00000288602",
  "transcriptIdVersion": "6",
  "geneId": "ENSG00000157764",
  "refseqMrnaId": "NM_004333",
  "ccdsId": "CCDS5863",
  "hugoSymbols": ["BRAF"],
  "proteinId": "ENSP00000288602",
  "proteinLength": 766,
  "uniprotId": "P15056",
  "utrs": [
    { "type": "three_prime_UTR", "start": 140434279, "end": 140434396, "strand": -1 },
    { "type": "five_prime_UTR", "start": 140624504, "end": 140624564, "strand": -1 }
  ],
  "exons": [ "...18 exons..." ],
  "pfamDomains": [ "...3 domains..." ]
}
```

### `/signal/mutation`

By gene (`?hugoGeneSymbol=BRCA1`), by a list of genes (POST), or by
coordinates. A germline record carries the per-tumour-type statistics; a
somatic one carries only the counts.

```bash
curl "http://localhost:38080/signal/mutation/hgvs/17:g.41246547G%3EA"
```

```json
[{
  "hugoGeneSymbol": "BRCA1",
  "chromosome": "17",
  "startPosition": 41246547,
  "endPosition": 41246547,
  "referenceAllele": "G",
  "variantAllele": "A",
  "mutationStatus": "germline",
  "pathogenic": "0",
  "overallNumberOfGermlineHomozygous": 0,
  "mskExperReview": false,
  "generalPopulationStats": {
    "counts":      { "impact": 1, "eur": 0, "afr": 0, "asn": 0, "asj": 0, "oth": 1 },
    "frequencies": { "impact": 5.83022e-05, "eur": 0, "afr": 0, "asn": 0,
                     "asj": 0, "oth": 0.0004752852 }
  },
  "statsByTumorType": [{
    "tumorType": "Endometrial Carcinoma",
    "nCancerTypeCount": 1,
    "fCancerTypeCount": 0.0018281536,
    "fBiallelic": 1,
    "ageAtDx": 59,
    "tmb": 0.8777149919,
    "msiScore": 3.07,
    "numberWithSig": 1,
    "hrdScore": { "lst": 0, "ntelomericAi": 1, "fractionLoh": 0.2788267592 },
    "numberOfGermlineHomozygous": 0
  }],
  "countsByTumorType": [ "...one per tumour type..." ],
  "biallelicCountsByTumorType": [ "..." ],
  "qcPassCountsByTumorType": [ "..." ]
}]
```

Responses are large — BRCA1 is 619 records and about 5 MB — because each
record repeats all sixty tumour types in three arrays. That is what Genome
Nexus sends too.

### `/version`

```json
{
  "annotationSourcesInfo": [
    { "id": "vibe-vep", "name": "vibe-vep", "version": "dev",
      "type": "mirrored",
      "description": "Variant effect prediction from GENCODE transcript sequences.",
      "url": "https://github.com/inodb/vibe-vep" },
    { "id": "gencode", "name": "GENCODE", "version": "GRCh37", "type": "mirrored",
      "description": "Gene annotation the consequences are predicted against.",
      "url": "https://www.gencodegenes.org/" }
  ],
  "genomeNexus": { "server": { "version": "dev", "static": true } },
  "vep":         { "server": { "version": "dev", "static": true } }
}
```

One entry per source that loaded, so this doubles as the answer to "which
reference data is this server actually using".

## Which genome-nexus endpoints this serves

37 of the 47 routes genome-nexus declares. The ten it does not are listed
below with the reason, because an endpoint that answers emptily is worse than
one that is absent: a client cannot tell the difference.

| Area | Served |
|---|---|
| `/annotation`, `/annotation/genomic`, `/annotation/summary`, `/hgvs` | GET and POST |
| `/cancer_hotspots` | genomic, hgvs, transcript, proteinLocations |
| `/ensembl` | transcript, canonical-transcript, canonical-gene, xrefs |
| `/signal/mutation` | by gene, by gene list, by coordinates |
| `/nucleotide_context`, `/mutation_assessor`, `/pfam/domain`, `/ptm/experimental` | GET and POST |

`/annotation` takes `fields=`, and of the nine values genome-nexus accepts
this honours seven: `annotation_summary`, `clinvar`, `hotspots`,
`my_variant_info`, `nucleotide_context`, `ptms`, `signal`.

**Not served, and why:**

- `/my_variant_info/variant`, `/pdb/header`, `/xrefs/{accession}` — these
  proxy myvariant.info, RCSB and Ensembl. Whether this server should call
  out to a third party at request time is a decision about what it is for,
  not a gap in what it can compute.
- `/search`, `/signal/search` — each is a multi-strategy engine over an index
  genome-nexus builds at startup, searching by symbol, region, variant and
  alteration. Half of either would return fewer results than genome-nexus
  without saying so.
- `/annotation/dbsnp` — needs the dbSNP index, which is a 17 GB download.
- `/curious_cases` — a demonstration endpoint; the deployed genome-nexus
  answers it with an empty body.
- `fields=mutation_assessor` and `fields=oncokb` — the Mutation Assessor
  service was retired upstream and genome-nexus answers null for it; OncoKB
  needs a token for a service this does not call.

## Reference data

`vibe-vep download` fetches everything below into
`~/.vibe-vep/<assembly>/raw/` (override the root with `$VIBE_VEP_DATA_DIR`).
`vibe-vep prepare` turns it into the cache and indexes the server reads.

Three of these decide whether the server's answers match a Genome Nexus
deployment's rather than merely resembling them, and the server logs at
startup which of them it found:

| File | What it decides |
|---|---|
| `ensembl_biomart_canonical_transcripts_per_hgnc.txt` | Which transcript a variant is reported on, and the gene's approved symbol and Entrez id |
| `cancerGeneList.tsv` | Which gene a variant falling in two of them is reported against |
| `VUEs.json` | Where published evidence overrules the predicted protein effect |

Without the canonical transcript table the server falls back to Ensembl's own
canonical flags, which for a cancer panel is usually the wrong transcript.

### Where each file comes from

Sizes are for GRCh37 and were measured, not estimated.

| id | file | origin | size |
|---|---|---|---|
| gencode | `gencode.v19.annotation.gtf.gz`, `.pc_transcripts.fa.gz` | [GENCODE](https://www.gencodegenes.org/) via EBI FTP | 36 + 27 MB |
| gencode | `GRCh37.p13.genome.fa.gz` | GENCODE via EBI FTP | 767 MB |
| hgnc | `ensembl_biomart_canonical_transcripts_per_hgnc.txt` | [genome-nexus-importer](https://github.com/genome-nexus/genome-nexus-importer) `data/<bundle>/export/` | 22 MB |
| ensembl | `ensembl_biomart_transcripts.json.gz` | genome-nexus-importer `data/<bundle>/export/` | 26 MB |
| — | `annotation_version.txt` | genome-nexus-importer `data/<bundle>/export/` | 3 KB |
| pfam | `pfamA.txt`, `ensembl_biomart_pfam.txt` | genome-nexus-importer | 0.8 + 13 MB |
| ptm | `ptm.json.gz` | genome-nexus-importer `data/ptm/export/` | 18 MB |
| cancer_hotspots | `hotspots_v2_v3_and_3d.txt`, saved as `hotspots_v2_and_3d.txt` | genome-nexus-importer `data/<bundle>/export/` | 1.4 MB |
| signal | `mutations.json.gz`, saved as `signal_mutations.json.gz` | genome-nexus-importer `data/signal/export/` | 34 MB, builds a 155 MB index |
| oncokb | `cancerGeneList.tsv` | [OncoKB](https://www.oncokb.org/cancerGenes); a copy ships in this repo | 0.2 MB |
| revue | `VUEs.json` | [reVUE-data](https://github.com/knowledgesystems/reVUE-data) | 0.4 MB |
| uniprot | `enst_to_uniprot_mapping_id.txt` | genome-nexus-importer | 3.8 MB |
| refseq | `ensembl_refseq_mrna.GRCh37.tsv.gz` | Ensembl | 0.2 MB |
| clinvar | `clinvar.vcf.gz` | [ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/) NCBI FTP | 191 MB |
| alphamissense | `AlphaMissense_hg19.tsv.gz` | [AlphaMissense](https://github.com/google-deepmind/alphamissense), CC BY 4.0 | 594 MB |
| sift, polyphen | `translation_md5.txt.gz`, `protein_function_predictions.txt.gz` | Ensembl variation FTP: `pub/grch37/release-115/` for GRCh37, otherwise the release matching GENCODE | 3.7 GB (GRCh37), 5.6 GB (GRCh38) |

### Checking more than the canonical transcript

A MAF carries one transcript per variant, so comparing MAFs checks only the
one genome-nexus picked as canonical. A variant reaches many more, and the
`/annotation` endpoints report all of them.

`TestTranscriptCoverage` checks that set directly: for a stratified sample of
the MSK-IMPACT cohort it asks both servers about each variant and compares
which transcripts came back. A transcript genome-nexus reports and vibe-vep
does not is a failure; the reverse is listed but allowed, since those are
transcripts GENCODE has and the oracle's VEP cache does not annotate against.

It runs in the same two passes as the response diff, so a replay needs no
network:

```bash
APIDIFF_MODE=capture APIDIFF_BASE=https://vep111.genomenexus.org APIDIFF_DELAY=1s \
  go test -tags apidiff ./internal/server/ -run TestTranscriptCoverage -v
APIDIFF_MODE=replay APIDIFF_BASE=http://localhost:38081 \
  go test -tags apidiff ./internal/server/ -run TestTranscriptCoverage -v
```

### Why the Ensembl transcript records are a file and not the GENCODE cache

The `/ensembl` endpoints report a transcript's CCDS and RefSeq accessions, its
exon identifiers and versions, and its Pfam domain ranges. The GENCODE GTF
carries none of those, so they cannot be derived from the transcript cache
however much is read from it.

genome-nexus answers those endpoints from its `ensembl.transcript` collection,
which genome-nexus-importer publishes as
`ensembl_biomart_transcripts.json.gz`. vibe-vep reads the same file into
`ensembl_transcripts.sqlite` (215,170 transcripts, 336 MB, about 15 seconds to
build), so the two agree by construction rather than by effort.

Without it those endpoints still answer, from the GENCODE cache, with the
fields it can supply and no others.

`VUEs.json` is the one that moves: reVUE publishes new findings, and a Genome
Nexus deployment re-reads the catalogue every time it starts. This server
reads the downloaded copy instead, which keeps a run reproducible but means a
stale copy quietly reports the predicted effect for a variant the catalogue
has since revised. It logs the number of effects it loaded at startup, and
`vibe-vep download` refreshes it.

See [Annotation Sources](../annotation-sources/) for what each source
contributes to an annotation and how it is matched.
