---
title: Annotating a File
description: Annotate a MAF, or any table with genomic location columns, from the command line.
weight: 2
aliases:
  - /docs/annotating-a-file/
---

Two shapes of input come up constantly: a MAF, and a plain list of genomic
locations someone pasted out of a spreadsheet. Both go through the same
command, and neither needs converting first.

## 1. Install and download the data, once

```bash
go install github.com/inodb/vibe-vep/cmd/vibe-vep@latest

# GRCh37 (MSK-IMPACT, cBioPortal); use --assembly GRCh38 for GRCh38
vibe-vep download --assembly GRCh37
vibe-vep prepare  --assembly GRCh37
```

`download` fetches 961 MB into `~/.vibe-vep/grch37/raw/` — the GENCODE
annotation and transcript sequences, the genome reference, the canonical
transcript overrides, PFAM, PTM, hotspots, reVUE, UniProt and the Ensembl
tables. `prepare` turns them into the on-disk caches, which takes about 90
seconds and brings the installed total to 2.3 GB. `annotate` would build them
on first use anyway, so running `prepare` just moves the wait somewhere
predictable.

An interrupted download resumes where it stopped, so running the command
again after a dropped connection picks up the partial file rather than
starting over.

Set `VIBE_VEP_DATA_DIR` to put the data somewhere other than `~/.vibe-vep`.
`--skip-genome` omits the 805 MB genome reference, at the cost of hgvsg being
reported where the query put the change rather than where HGVS requires it.

Cancer hotspots are downloaded and annotated by default. The other optional
sources — ClinVar, AlphaMissense, SIFT, PolyPhen-2, gnomAD, dbSNP, Mutation
Assessor — are off, because of what they cost to fetch and store: SIFT and
PolyPhen-2 share one 3.7 GB download on GRCh37 and build a 2.4 GB index. Turn
one on and download again:

```bash
vibe-vep config set annotations.clinvar true
vibe-vep download --assembly GRCh37    # only fetches what is missing
```

## 2a. You have a MAF

```bash
vibe-vep annotate maf --assembly GRCh37 -o annotated.maf data_mutations.txt
```

Every column of the input is passed through byte for byte, and the annotations
are appended as `vibe.*` columns: `vibe.hugo_symbol`, `vibe.consequence`,
`vibe.variant_classification`, `vibe.transcript_id`, `vibe.hgvsc`,
`vibe.hgvsp`, `vibe.hgvsp_short`, the three canonical flags, `vibe.all_effects`
and a column per enabled annotation source.

To overwrite the MAF's own `Hugo_Symbol`, `Consequence`,
`Variant_Classification`, `Transcript_ID`, `HGVSc`, `HGVSp` and `HGVSp_Short`
in place instead of appending, pass `--replace`.

The columns it reads are the MAF's own: `Chromosome`, `Start_Position`,
`End_Position`, `Reference_Allele`, `Tumor_Seq_Allele2`.

## 2b. You have genomic locations only

Give it the file. The location columns are found by name, so no conversion
step is needed:

```bash
vibe-vep annotate maf --assembly GRCh37 -o annotated.tsv variants.tsv
```

```
sample  chr  pos        ref  alt  notes           vibe.hugo_symbol  vibe.consequence     ...
P-01    7    140453136  A    T    found by panel  BRAF              missense_variant
P-02    12   25398284   C    T    hotspot         KRAS              missense_variant
```

Recognised spellings, ignoring case, spaces, underscores, dots and hyphens:

| needed | accepted as |
|---|---|
| chromosome | `Chromosome`, `chrom`, `chr`, `#CHROM`, `contig`, `seqname`, `seqnames`, `refname` |
| start | `Start_Position`, `start`, `pos`, `position`, `begin`, `start_pos`, `begin_position` |
| end *(optional)* | `End_Position`, `end`, `stop`, `end_pos`, `stop_position` |
| reference allele | `Reference_Allele`, `ref`, `reference`, `ref_allele`, `reference_base`, `reference_bases`, `allele1` |
| variant allele | `Tumor_Seq_Allele2`, `alt`, `variant_allele`, `alt_allele`, `alternate`, `alternate_allele`, `alternate_base`, `alternate_bases`, `observed_allele`, `mutant_allele`, `allele2` |

Where more than one spelling is present the one listed first wins, so a real
MAF is read by its own column names no matter what else the file carries.

Tab- and comma-separated files are both read, and the output keeps whichever
the input used — a CSV in gives a CSV out. Every other column in the file is
carried through untouched, so sample ids, read counts and free-text notes
survive.

Where the end column is missing it is taken to be a one-base change at
`start`. Deletions and insertions can be written either MAF-style, with `-`
for the absent allele, or with explicit coordinates.

### A file with no header at all

Read positionally, as chromosome, start, end, reference, variant — or
chromosome, position, reference, variant when there are four columns:

```
7   140453136  140453136  A   T
12  25398284   25398284   C   T
17  7577120    7577121    CA  -
```

```bash
vibe-vep annotate maf --assembly GRCh37 locations.tsv
```

The synthesised header uses the MAF names, so the output is a MAF.

## Useful flags

| flag | effect |
|---|---|
| `-o <file>` | write to a file instead of stdout |
| `--canonical` | only the canonical transcript |
| `--pick` | one annotation per variant, best transcript |
| `--most-severe` | one annotation per variant, highest impact |
| `--exclude-columns a,b` | drop output columns |
| `--replace` | overwrite the core MAF columns in place |

`annotate table`, `annotate file`, `annotate tsv` and `annotate csv` all name
the same command.

## Annotating from a server instead

For a pipeline that already speaks the Genome Nexus API, run vibe-vep as the
server and point the client at it — no MongoDB, no Genome Nexus service:

```bash
vibe-vep serve --assembly GRCh37 --port 38080
```

See [Annotation Server]({{< relref "/docs/how-to-use/annotation-server" >}}).
