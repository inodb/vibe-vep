---
title: Annotation Sources
description: Data sources available for variant annotation.
weight: 4
aliases:
  - /docs/annotation-sources/
---

## Core

- **GENCODE**: Gene annotations from [GENCODE](https://www.gencodegenes.org/) — transcripts, exons, CDS coordinates

## Annotation Sources

Cancer Hotspots is downloaded and switched on by default. Everything else in
this table is opt-in, because of what it costs to fetch and store.

| Source | Match Level | Assembly | Data Size | Description |
|--------|------------|----------|-----------|-------------|
| **OncoKB** | Gene symbol | Any | ~50 KB | Cancer gene classification (ONCOGENE/TSG) from [OncoKB](https://www.oncokb.org/) |
| **AlphaMissense** | Genomic (chr:pos:ref:alt) | GRCh38 | ~643 MB | Missense pathogenicity scores from [AlphaMissense](https://github.com/google-deepmind/alphamissense) (Cheng et al., Science 2023). CC BY 4.0 |
| **ClinVar** | Genomic (chr:pos:ref:alt) | GRCh38 | ~182 MB | Clinical significance from [ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/) (4.1M variants) |
| **Cancer Hotspots** *(default)* | Protein position (transcript + AA pos) | Any | ~1.4 MB | Recurrent mutation hotspots from [cancerhotspots.org](https://www.cancerhotspots.org/), v2 and v3 |
| **SIGNAL** | Genomic (chr:pos:ref:alt) | GRCh37 only | ~32 MB + 34 MB | Germline mutation frequencies from [SIGNAL](https://signal.mutationalsignatures.com/), plus the mutation catalogue the `/signal/mutation` endpoints serve |
| **SIFT** | Protein (peptide MD5) | Any | 3.7-5.6 GB (shared) | SIFT missense prediction scores via [Ensembl](https://ftp.ensembl.org/pub/) variation database |
| **PolyPhen-2** | Protein (peptide MD5) | Any | 3.7-5.6 GB (shared) | PolyPhen-2 HumVar missense prediction scores via [Ensembl](https://ftp.ensembl.org/pub/) variation database |
| **dbSNP** | Genomic (chr:pos:ref:alt) | GRCh38 | ~17 GB | RS identifiers from [dbSNP](https://www.ncbi.nlm.nih.gov/snp/) |

## Match Levels

**Match level** determines how each source links to variants:

- **Genomic**: matches on exact chr:pos:ref:alt — assembly-specific (GRCh37 vs GRCh38)
- **Protein position**: matches on transcript + amino acid position — transcript-version sensitive. Hotspot positions are only annotated when the annotation's transcript matches the hotspot's transcript.
- **Protein (peptide MD5)**: matches on MD5 hash of the protein sequence + amino acid position + alternate residue. Assembly-independent since it operates on protein sequences, not genomic coordinates.
- **Gene symbol**: matches on gene name only — assembly-independent

## Storage

### Genomic index

Genomic annotation sources (AlphaMissense, ClinVar, SIGNAL, gnomAD, dbSNP) are merged into a single SQLite database (`genomic_annotations.sqlite`) with a `WITHOUT ROWID` clustered primary key on `(chrom, pos, ref, alt)`. This gives ~1-5us point lookups with near-zero Go heap via mmap — one DB lookup per variant instead of many.

All variants are stored with normalized coordinates:
- **Chromosome**: without "chr" prefix (e.g. "12", not "chr12")
- **Position and alleles**: canonical MAF-style (no anchor base for indels). VCF-style indels are normalized during build and lookup, so both formats match correctly.

### SIFT/PolyPhen-2 predictions

SIFT and PolyPhen-2 predictions are stored in a separate SQLite database (`ensembl_sift_polyphen.sqlite`), built from Ensembl's [variation database MySQL dumps](https://ftp.ensembl.org/pub/). The data contains pre-computed prediction matrices for every possible amino acid substitution in every Ensembl protein.

**Data source:** Ensembl runs SIFT 6.2.1 and PolyPhen-2 2.2.3 on their proteome and publishes the results as `protein_function_predictions.txt.gz` in the MySQL dump for each release. This is the same data that Ensembl VEP uses — no registration or external tools required.

**How it works:**
1. `vibe-vep download` fetches two files from the Ensembl FTP (3.7 GB for GRCh37, 5.6 GB for GRCh38):
   - `translation_md5.txt.gz` — maps translation IDs to peptide sequence MD5 hashes
   - `protein_function_predictions.txt.gz` — gzip-compressed binary prediction matrices
2. `vibe-vep prepare` (or first annotation run) builds a local SQLite keyed by `(md5, analysis)`
3. During annotation, for each missense variant, the CDS sequence is translated to protein, MD5-hashed, and used to look up the prediction matrix. The matrix is indexed by amino acid position and alternate residue to retrieve the SIFT/PolyPhen score and qualitative prediction.

**Binary matrix format:** Each prediction is a 16-bit little-endian value: top 2 bits encode the qualitative prediction, bottom 10 bits encode the score (0-1000, divided by 1000). A value of 0xFFFF indicates the reference amino acid (no prediction). Matrices have a 3-byte header followed by 20 entries per amino acid position (one per possible substitution in alphabetical order: A, C, D, E, F, G, H, I, K, L, M, N, P, Q, R, S, T, V, W, Y).

**Version matching:** for GRCh38, vibe-vep downloads predictions from the Ensembl release that matches the GENCODE gene models in use (GENCODE v45 = Ensembl 111), a mapping maintained in `gencodeEnsemblMap` in `download.go`.

GRCh37 is deliberately different. Its gene models are GENCODE v19, which `gencodeEnsemblMap` pairs with Ensembl 75 — and release 75's `protein_function_predictions.txt.gz` is still served, so reading it fails silently rather than returning a 404. But those scores were computed in 2013-14 and disagree with every current Ensembl tool. Because GRCh37's gene set has been frozen since, the peptides are unchanged in the releases that followed, and so are the MD5s these tables are keyed by: release 115 lists the same `translation_md5_id` for BRAF, KRAS, TP53 and PIK3CA as release 75 does. vibe-vep therefore reads the newer scores for the same peptides, from the frozen GRCh37 tree at `pub/grch37/release-115/`, pinned as `ensemblVariationReleaseGRCh37`.

**PolyPhen model:** vibe-vep stores HumVar, not HumDiv. VEP reports HumVar unless asked for HumDiv — its `--humdiv` flag reads "instead of the default humVar" — so HumVar is what Genome Nexus serves and what vibe-vep has to store to agree with it. HumDiv scores the same substitution higher.

**Dump parsing:** the MySQL dump escapes a byte it cannot write literally by putting a backslash in front of that same byte, not by substituting a letter. A prediction matrix that happens to contain a `0x0A` therefore spans what looks like two lines, and a reader that splits on every newline stores the fragment before it — a gzip stream missing its tail. Records are split only on an unescaped newline (see `splitEscapedLines`).

**Initiator codons:** the lookup key is the MD5 of the translated protein, and Ensembl writes residue 1 as `M` whatever the initiator codon spells. MYC and WT1 both initiate at CUG. Translating that literally yields a peptide one residue different whose MD5 is a different key — and, because Ensembl has stored such peptides too, one that finds a matrix and answers with another protein's scores rather than nothing at all. vibe-vep forces residue 1 to `M` for any CDS that is complete at its 5' end.

**Validation:** measured against Ensembl VEP (`grch37.rest.ensembl.org`) over 988 distinct missense SNVs drawn from MSK-IMPACT in two independent samples — 3,952 field comparisons, agreeing exactly on `sift_score`, `sift_prediction`, `polyphen_score` and `polyphen_prediction`.

**Coverage:** 92.8% of GENCODE v45 protein-coding transcripts have matching predictions in Ensembl 111 (99.0% of canonical transcripts). The remaining ~7% are proteins where Ensembl did not compute SIFT/PolyPhen predictions (e.g. too short, non-standard). Variants in unmatched proteins simply receive no SIFT/PolyPhen annotation — the same behavior as Ensembl VEP itself.

**Output columns:**

| Column | Range | Description |
|--------|-------|-------------|
| `sift.score` | 0-1 | SIFT score (lower = more damaging) |
| `sift.prediction` | tolerated, deleterious, tolerated_low_confidence, deleterious_low_confidence | Qualitative SIFT prediction |
| `polyphen.score` | 0-1 | PolyPhen-2 HumVar score (higher = more damaging) |
| `polyphen.prediction` | probably_damaging, possibly_damaging, benign, unknown | Qualitative PolyPhen-2 prediction |

### Variant cache

The DuckDB variant cache (`variant_cache.duckdb`) is separate from both — used for `--save-results` / `--from-cache` / `export parquet` post-analysis.

## Enabling Sources

```bash
# AlphaMissense (GRCh38): download + prepare + enable
vibe-vep config set annotations.alphamissense true
vibe-vep download  # fetches ~643 MB
vibe-vep prepare   # builds SQLite index

# ClinVar (GRCh38): download + enable
vibe-vep config set annotations.clinvar true
vibe-vep download  # fetches ~182 MB clinvar.vcf.gz

# Hotspots: downloaded and enabled by default, nothing to configure.
# Set a path only to override the downloaded copy:
vibe-vep config set annotations.hotspots /path/to/hotspots_v2_and_3d.txt

# SIGNAL (GRCh37 only): enable
vibe-vep config set annotations.signal true
vibe-vep download  # fetches the frequencies table and the mutation catalogue
vibe-vep prepare   # builds signal_mutations.sqlite (155 MB)

# SIFT + PolyPhen-2 (via Ensembl): download + enable
vibe-vep config set annotations.sift true
vibe-vep config set annotations.polyphen true
vibe-vep download  # fetches 3.7 GB (GRCh37) or 5.6 GB (GRCh38) from Ensembl FTP

# dbSNP RS IDs: download + enable
vibe-vep config set annotations.dbsnp true
vibe-vep download  # fetches ~17 GB dbsnp.vcf.gz
```

Use `vibe-vep version` to see which sources are loaded and `vibe-vep version --maf-columns` for the full column mapping.
