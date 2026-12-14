# pickaxe
Virus discovery pipeline

# Overview
Pickaxe identifies potential infectious agents in NGS sequencing reads. It reports on the number of alignments to each virus and metrics such as sequence coverage and average depth. Reads are assembled into contigs for novel virus discovery using search algorithms such as BLAST.

# Documentation
This README.md and for more details run `pickaxe.pl -h`

# Installation
+ Install [annotater](https://github.com/pcantalupo/annotater) and test that it is working.
+ Add the `pickaxe` folder to PATH and `pickaxe/lib` to PERL5LIB.
+ Set `BOWTIE2_INDEXES`, and unless you use `--remotetax`, also `TAXASQL`, `NAMESDMP` and `NODESDMP`, in the shell that runs `pickaxe.pl`. `sbatch` passes that shell's environment into the job. At startup the job checks these variables, checks that the PICKAXE, annotater and RepeatMasker scripts are on PATH, and checks that each Perl script compiles; if any check fails it exits with `ERROR: preflight: ...`.
+ `pickaxe.pl` writes `#SBATCH --constraint=amd` into each job file by default. Before submitting, it asks `sbatch --test-only` whether the cluster accepts the constraint and stops with an error if not. Use `--constraint FEATURE` for another Slurm node feature, or `--constraint ''` for none. A `SBATCH_CONSTRAINT` environment variable overrides the `#SBATCH` line.
+ Install the following software. The listed version may not be absolutely required.  Other versions were not tested
  + samtools 1.14
  + bowtie2 2.5.4
  + cutadapt 5.1
  + PRINSEQ-lite 0.20.4
  + RepeatMasker open-4.0.7
  + megahit 1.2.9 (or clc_assembler 5.1.1.184548-201811011136)
  + blast+ 2.13.0
  + diamond 2.0.15,2.2.2
  + rapsearch v2.24 (optional)
  + sra-tools 3.2.1 (optional; `fasterq-dump` downloads SRA accessions)
+ The report commands run in your own shell, not in the job, so the tools they call must be on PATH there:

  | Command | Needs on PATH |
  |---|---|
  | `--collate blast` | nothing beyond PICKAXE and annotater's Perl modules |
  | `--collate virus` | `samtools` |
  | `--collate both` | `samtools` |
  | `--extendcontigs` | `blastn` and `makeblastdb` (blast+), `samtools` |
  | `--stats` | nothing; it reads each sample's `pickaxe.job.<ID>.out` |

  `--collate virus`/`both` and `--extendcontigs` stop with an error if `samtools` or `blastn` is missing.

# Test Dataset

This example uses 5000 reads from `SRR11074364` which is RNA-Seq of Human
RPTE cells infected by the virus BKV.  Switch to the `t` directory and run
the following.  Depending on your computer, this will take about 1 hour. 
The test commands run pickaxe with many default parameters and requires the
following 1) ref_viruses_rep_genomes bowtie2 index and the ref_viruses_rep_genomes.fa
file used to create the index, 2) ref_viruses_rep_genomes blast database, and 3)
the NCBI taxonomy database.  Note: add --shell parameter to run without
submitting a SLURM sbatch job. If you do not have these items installed, see the Docker section below.
On the Pitt HTC cluster, `t/fasttest.sh` runs every step against small references on `/vast` in under a minute; see `t/README.md`.

```
pickaxe.pl --rm_default_index SRR11074364_
pickaxe.pl --collate both SRR11074364_
pickaxe.pl --extendcontigs SRR11074364_
pickaxe.pl --stats SRR11074364_
```

This will generate the following output files:

```
report_BLAST.tsv
report_ViralRefSeq.tsv
SRR11074364_.pickaxe/
├── annotator/
├── assembly.ra.tsv
├── assembly.RM.fa
├── assembly.RM.fa.fai
├── extendedcontigs/
├── kv.vrs.hg19.bam
├── okfiles/
├── pickaxe.job
├── pickaxe.job.SRR11074364_.out
├── pickaxe.OK
├── software_versions.tsv
├── SRR11074364_1_5k.fastq -> /path/to/t/SRR11074364_1_5k.fastq
├── SRR11074364_2_5k.fastq -> /path/to/t/SRR11074364_2_5k.fastq
└── unmapped.fq.gz
```

The description of the files:
+ `unmapped.fq.gz` - 'non-host' reads that survived QC filtering and subtraction against host genomes.
+ `assembly.RM.fa` - raw contigs
+ `kv.vrs.hg19.bam` - bowtie2 alignments to the Viral RefSeq database
+ `annotator/` - folder containing raw results of [annotater](https://github.com/pcantalupo/annotater)
+ `report_ViralRefSeq.tsv` - summarization of the alignments to each virus reference sequence
+ `report_BLAST.tsv` - contig annotation results of the BLAST pipeline
found in the BAM file
+ `extendedcontigs` - folder containing extended contigs

## Expected results

The `report_ViralRefSeq.tsv` file should show the following: number of alignments to BKV ~1500 (column 'aligns'), sequence coverage ~87% (column 'seqcov') and average depth ~22 (column 'avgdepth').

The longest contig annotated by the BLAST pipeline as BKV should be ~2100bp (see `report_BLAST.tsv`).


# Troubleshooting

## `Use of uninitialized value $fhmappings in unlink ... prinseq-lite.pl`

Harmless warning from a bug in PRINSEQ-lite 0.20.4. It appears when a preprocessing chunk has zero reads that pass the prinseq filters. No reads are lost and the run continues; `preprocessing.sh` writes an empty chunk file in that case.


# Docker

You can test pickaxe using the Docker image if you do not have any of the required databases or dependencies installed. First install Docker on your system and build the pickaxe image:

`docker build -t pickaxe .`

Then enter the `t` directory and follow the instructions in `t/README.md`



