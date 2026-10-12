# Data Provenance

Every sequence input used by this project, with its origin, and an explicit
statement of whether it is experimental or simulated. Written because the
benchmark sample names asserted origins the files do not have (see
`AUDIT_FINDINGS.md` F32).

All external accessions below were verified against the ENA Portal API
(`https://www.ebi.ac.uk/ena/portal/api/filereport`) and NCBI record headers on
2026-08-18. Nothing in this file is asserted from memory.

## Reference databases

| Database | Use | Local artefact |
|---|---|---|
| VFDB | virulence factor reference sequences | seeded into `virulence_factors` |
| CARD | AMR reference sequences + ARO ontology | seeded into `amr_entries`; `aro.owl` for drug-class decoding (8,564 labelled terms) |

Drug classes are decoded from the ARO ontology, not from keyword matching on
gene names (F5/F9). ARO:3000873 = TEM-1 was verified against the local
ontology, and a test now pins it (`test_reference_parsers.py`).

## Sequence inputs

### `ecoli_O157H7_reference.fasta` — reference sequence
NCBI GenBank, *Escherichia coli* O157:H7 str. Sakai:
`BA000007.3` (chromosome), `AB011548.2` (plasmid pOSAK1), `AB011549.2`
(plasmid pO157). 3 records, 5.59 Mb. **Error-free reference, not reads.**
Used as T1, an upper bound on sensitivity.

### `ecoli_O157H7_simulated.fasta` — SIMULATED reads
8,201 records. Every header carries Badread simulator provenance
(source contig, strand, source coordinates, `read_identity`). 81.9% of records
are `read_identity=100.000%`. Includes deliberate `junk_seq` / `random_seq`
decoy records. Derived from `ecoli_O157H7_reference.fasta`.
**Simulated, not experimental.** Used as T2.

### `ecoli_O157H7_real_sra.fasta` — SIMULATED reads, misleading filename
16,685 records. Despite `_real_sra` in the name, **this file contains no SRA
data**: every record carries Badread simulator headers derived from the same
`BA000007.3` reference, with 81.0% of records error-free. It is a second
Badread run at higher depth, not experimental data.

Consequence: T1 and T3 are the same organism aligned against the same
databases, and after de-duplication both yield exactly 305 hits against the
same 289 subjects — the hit sets differ only in query identifiers and strand
orientation of the subject coordinates. T3 therefore does **not** provide an
independent real-data measurement, and the T1→T2→T3 "error gradient" the
thesis draft claimed cannot be read from these files. The file is retained
under its original name so existing database rows remain traceable; the
`samples.provenance` column and this document carry the correction.

Also note the extension is wrong: the file is FASTQ content in a `.fasta`
file. Format is detected from content, not extension (F1).

### `mrsa_reference.fasta` + `mrsa_reference.gff` — reference + ground truth
NCBI RefSeq `NC_002952.2`, *Staphylococcus aureus* subsp. *aureus* MRSA252,
complete genome, 2,902,619 bp. The accompanying GFF3 is NCBI `annotwriter`
output and is the **only ground-truth annotation in the project**; it is what
makes T4 the sole benchmark with a computable recall. Used as T4.

### `mrsa_nanopore_sra.fasta` — REAL ONT reads
5,000-record subset of **ENA run `ERR16664341`**: *Staphylococcus aureus*,
Oxford Nanopore **GridION**, study `PRJEB108014` ("Replicate reference
dataset, and unknown outbreak datasets used to test OxBreaker"), 344,089 reads
in the full run.

The subset totals 5,771,498 bp against a 2,902,619 bp genome = **1.99x
coverage**. This number governs the interpretation of T5: at ~2x depth, most
genes are not covered by any read, so a low recall here is a statement about
depth, not about classifier accuracy. Used as T5.

### `metagenomic_nanopore_sra.fasta` — SYNTHETIC two-organism mixture
5,000 records: 2,500 from **ENA `ERR16664341`** (*S. aureus*, GridION,
`PRJEB108014`) + 2,500 from **ENA `DRR198813`** (*E. coli* O157:H7 str. Sakai,
Oxford Nanopore **MinION**, study `PRJDB9013`, "Benchmarks of de novo
assemblers for bacterial genomes", 830,371 reads in the full run).

Both source runs are real ONT data. The **mixture is synthetic** — constructed
locally by concatenating subsets of two single-isolate runs. It is a
two-organism control, **not a clinical metagenome**, and must not be described
as one: it has no environmental or host background, no abundance skew, and no
uncultured taxa.

### `mislabelled.fasta` — test fixture
Small hand-made file with FASTQ content under a `.fasta` extension, used by the
format-detection tests (F1). Not a biological sample.

## Where this is recorded in the database

`samples.provenance` (TEXT) carries a per-sample provenance string for all 8
rows; it was NULL for every row before this document was written. Query it with:

```sql
SELECT sample_name, provenance FROM samples ORDER BY id;
```

## What is NOT available

- No real *E. coli* SRA reads were used in T1-T3. The only real E. coli ONT
  reads present in the project are the 2,500 `DRR198813` records inside the
  synthetic mixture.
- No clinical isolate, patient-derived, or metagenomic sample is present.
- No replicate runs: every sample is n=1, so no confidence interval on any
  recall figure can be computed from these data.
