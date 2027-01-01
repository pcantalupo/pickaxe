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
+ `pickaxe.pl` writes `#SBATCH --constraint=amd` into each job file by default. Before submitting, it asks `sbatch --test-only` whether the cluster accepts the constraint and stops with an error if not. Use `--constraint FEATURE` for another Slurm node feature, or `--constraint ''` for none. A `SBATCH_CONSTRAINT` environment variable overrides the `#SBATCH` line. With the `amd` constraint, it also writes `#SBATCH --prefer=turin`, so Slurm tries `turin` nodes first and then any `amd` node. The line is left out if `sbatch --test-only` rejects it (for example, the cluster has no `turin` feature) or if `SBATCH_CONSTRAINT` is set. `pickaxe.job` also has a temporary `#SBATCH --exclude=htc-n88` line, for a node with broken file locks on the HTC cluster. On any other cluster, delete that line, or `sbatch` fails with `Invalid node name specified`. `pickaxe.job` also sets `#SBATCH --partition=htc`; on a cluster without an `htc` partition, change or delete that line.
+ Install the following software. The listed version may not be absolutely required.  Other versions were not tested
  + samtools 1.14
  + bowtie2 2.5.4
  + cutadapt 5.1
  + fastp 1.0.1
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
  | `--collate virus` | `samtools`, only for samples without a `virus_report.tsv` |
  | `--collate both` | `samtools`, only for samples without a `virus_report.tsv` |
  | `--extendcontigs` | `blastn` and `makeblastdb` (blast+), `samtools` |
  | `--stats` | nothing; it reads each sample's `pickaxe.job.<ID>.out` |

  `--collate virus`/`both` and `--extendcontigs` stop with an error if a tool they need (`samtools` or `blastn`) is missing.
+ Each job appends to its sample's `pickaxe.job.<ID>.out`, so one file holds every attempt however many times a sample is restarted, separated by the `Pipeline starting:` line. A restart skips the steps that already finished, and those steps print their counts only on the attempt that ran them, so `--stats` reads the whole file and takes the last value it finds for each column. A column whose step never ran in any attempt is `NA`.
+ The job writes each sample's virus alignment summary to `virus_report.tsv` in the sample folder, and `--collate virus` joins these files into `report_ViralRefSeq.tsv`. For a sample without the file (run with an older version, or without the virus FASTA), `--collate virus` makes it from the BAM file and saves it, which is much slower. The job needs the FASTA file of the virus index: `--virusfasta`, or `ref_viruses_rep_genomes.fa` in `BOWTIE2_INDEXES` by default. If `pickaxe.pl` does not find it, it prints a warning and the job runs without writing the report. An existing `virus_report.tsv` is used as is, even with `--force` or another `--virusfasta`; delete it to make it again.
+ `--collate` does not overwrite a report that exists; add `--force` to replace it. Each report is checked separately, and `--collate virus` never changes `report_BLAST.tsv`.
+ `bin/join_vrs_taxonomy.R --report report_ViralRefSeq.tsv --taxonomy TAXONOMYFILE` adds virus taxonomy to the report from `--collate virus`. It joins the two TSV files on their `accession` columns and writes `report_ViralRefSeq.tax.tsv` and `report_ViralRefSeq.tax.xlsx` (change with `--outfile`). It needs the R packages `pacman`, `optparse`, `tidyverse`, `devtools` and [nvutils](https://github.com/pcantalupo/nvutils).
+ `bin/summary_report.R` prints a short summary of a finished batch to stdout and writes nothing. Run it from the folder where `pickaxe.pl` was run; it reads `report_BLAST.tsv`, `report_ViralRefSeq.tax.tsv` and `stats.tsv` from there. It reports, per sample, the contig counts and how many BLAST contigs the annotater left unannotated; then the unannotated contigs, the weakest e-values among annotated non-human contigs, the virus families present with phage dropped, the Polyomaviridae hits, and the non-phage viruses with more than 50 aligned reads ranked by coverage. The phage filter, the 50-read cutoff and the choice of sections are Paul's criteria, not the package's. It needs the R packages `pacman`, `tidyverse` and `devtools`.
+ `bin/pickaxe_status.sh -a SAMPLEFILE` summarizes the progress of a batch: the last finished step, the `Pipeline ended` messages and how many samples have each output file. Run it from the folder where `pickaxe.pl` was run. Without `-a` it reads samples piped to it (`head -n 20 aids.txt | pickaxe_status.sh`), else `aid.txt`.
+ `bin/pickaxe_status.R --aidfile SAMPLEFILE` summarizes the progress of a batch in a table with one row per sample, in the same order as the input: the Slurm job's ID and state, the number of raw reads in millions, such as `360.8M` (`num_reads`, the same count as `RawReads` in `--stats`, where each mate of a pair counts as one read; `NA` until preprocessing finishes), the last finished step with any error message from a failed job (`TBD` means no step has finished and there is no error), the `Pipeline ended` message, the subtraction databases (`subx`), whether each output file exists, the searches in the annotater config (`annotater_config`) and the Slurm job's time limit, elapsed time, CPUs, requested memory and node. The Slurm columns come from `sacct`, for the job that wrote the sample's job output; they are `NA` for a job that has not started, and all but `jobid` are `NA` on a machine without Slurm. Long `subx` and `annotater_config` values are shown as short labels, such as `human_v1`, which `assets/status_labels.tsv` defines; the second sheet of the XLSX spells out the labels used. A value without a label is shown in full; to label it, add a row with that exact text to `assets/status_labels.tsv`. Do not edit existing rows, or older samples lose their label. It writes `pickaxe_status.tsv` and `pickaxe_status.xlsx` (change with `--outfile`). `--verbose` adds a `flagstat` column, which applies only to BAM input. Run it from the folder where `pickaxe.pl` was run. Without `--aidfile` it reads samples piped to it (`head -n 20 aids.txt | pickaxe_status.R`), else `aid.txt`. It needs the R packages `pacman`, `optparse`, `tidyverse`, `devtools` and [nvutils](https://github.com/pcantalupo/nvutils).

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
├── cutadapt.log
├── extendedcontigs/
├── fastp.html
├── fastp.json
├── fastp.log
├── kv.vrs.hg19.bam
├── okfiles/
├── pickaxe.job
├── pickaxe.job.SRR11074364_.out
├── pickaxe.OK
├── software_versions.tsv
├── SRR11074364_1_5k.fastq -> /path/to/t/SRR11074364_1_5k.fastq
├── SRR11074364_2_5k.fastq -> /path/to/t/SRR11074364_2_5k.fastq
├── unmapped.fq.gz
└── virus_report.tsv
```

The description of the files:
+ `unmapped.fq.gz` - 'non-host' reads that survived QC filtering and subtraction against host genomes.
+ `fastp.json`, `fastp.html` - fastp preprocessing report (read counts before and after filtering, adapters found, quality)
+ `cutadapt.log`, `fastp.log` - the messages of each preprocessing tool, also copied into the job output
+ `fasterq-dump.log`, `download_reads.txt` - SRA input only: the messages of `fasterq-dump` and the number of reads it wrote
+ `assembly.RM.fa` - assembled contigs, with repeats in lowercase (not masked with `--skip_repeatmasker`)
+ `kv.vrs.hg19.bam` - bowtie2 alignments to the Viral RefSeq database
+ `virus_report.tsv` - this sample's rows of `report_ViralRefSeq.tsv`, without the header line; empty if no read aligned
+ `annotator/` - folder containing raw results of [annotater](https://github.com/pcantalupo/annotater)
+ `report_ViralRefSeq.tsv` - summarization of the alignments to each virus reference sequence
+ `report_BLAST.tsv` - contig annotation results of the BLAST pipeline
found in the BAM file
+ `extendedcontigs` - folder containing extended contigs

## Expected results

The `report_ViralRefSeq.tsv` file should show the following: number of alignments to BKV ~1500 (column 'aligns'), sequence coverage ~87% (column 'seqcov') and average depth ~22 (column 'avgdepth').

The longest contig annotated by the BLAST pipeline as BKV should be ~2100bp (see `report_BLAST.tsv`).


# Temporary files

In a Slurm job, the largest temporary files go to `$SLURM_SCRATCH`, the node's own disk, when the cluster sets it: the FASTQ files downloaded from SRA, `temp.fastq` and the SAM files of the subtraction step. Slurm deletes that folder when the job ends, so the downloaded FASTQ files are not kept. The job output names the folder on its `Temporary files:` line. Without `$SLURM_SCRATCH` (for example with `--shell` on a workstation or in Docker), these files go to the sample folder and the downloaded FASTQ files are kept.

The files needed to restart are always in the sample folder: the preprocessed reads (`temp.preprocessed.fastq.gz`) and the unmapped reads of each finished subtraction index. They are deleted when they are no longer needed. To restart a failed sample, run the same `pickaxe.pl` command again:

+ A job that failed before preprocessing finished starts from the beginning, including the download, if it used `$SLURM_SCRATCH`.
+ A job that failed during subtraction starts at the first unfinished index.
+ A job that failed later starts at the step that failed.

The job stops with an error if it cannot record that a step finished, or if RepeatMasker writes no masked contigs without reporting that there are no repeats. Both can happen over a disk quota. Free some space, then restart the sample.


# Resource use

Rough figures for **one sample of about 350 million reads**, measured on AMD Turin nodes of 128 cores and 1.5 TB of RAM. Scale by your own read count, and multiply by the number of samples you run at once. Treat them as an order of magnitude, not a specification.

+ **Wall clock** is 5 to 6 hours.
+ **Node-local scratch** peaks at about 110 GiB, roughly 0.3 GiB per million reads. Five samples measured individually peaked between 97 and 111 GiB.
+ **The sample folder** grows to about 20 GiB of intermediates while the job runs, and three samples measured mid-run held 16 to 22 GiB. The intermediates are deleted as the pipeline finishes with them, leaving under 100 MB per sample.
+ **Memory** is the resource a job dies on, not disk. Six cores at the default 8 GB per core, 48 GB in all, finished a sample with no out-of-memory kill. Slurm reports `MaxRSS` as that full 48 GB, but the cgroup counter behind it includes page cache, so read it as "the job stayed inside its limit", not as the amount actually needed.

Keep the large temporary files off a shared network filesystem. Writing them there caused repeated out-of-memory kills, because pages waiting to be written back to a slow filesystem count against the job's memory limit and cannot be reclaimed until they land. Raising the memory request did not fix it — the same samples were killed at 62.5 GB, again at 96 GB, and again at 125 GB. They finished at the original 62.5 GB once the large temporary files went to `$SLURM_SCRATCH`.

Scratch is per node, not per job, and is shared with every other job on that node, your own included. Samples that land on the same node need about 110 GiB each out of that one filesystem, so check its size before running many at once: five concurrent samples drew about 520 GiB of a 2.9 TiB node-local filesystem.

Scratch use is not flat. It peaks early in the run, falls to near zero, climbs again through assembly, then stays at zero for roughly the last 40% of the wall clock while the annotation steps run, which do no local I/O. A monitor that samples every few minutes can miss the early peak.


# Preprocessing

Step 3 pipes `cutadapt` straight into `fastp`. Both run multithreaded on `--cpus` cores, so the step no longer splits the reads into one chunk per core and concatenates the pieces back together; on a 185 GB FASTQ that concatenation alone took over six hours.

`cutadapt` keeps the adapter trimming it always did, with the same 13 adapters and the same `-n 15 -O 5`, so the file given to `--adapterfile` still uses cutadapt syntax. fastp replaces PRINSEQ-lite for quality and length filtering. fastp cannot anchor an adapter to the start of a read, which is what cutadapt's `-g` does, so adapter removal stays with cutadapt.

cutadapt also runs with `-m 1`, which drops reads that adapter trimming leaves empty. fastp 1.0.1 can stop early at such a read when it reads from a pipe. `RawReads` in `--stats` is the number of reads cutadapt read, so it includes the dropped reads.

The step stops with an `ERROR:` line if reads go missing: cutadapt must read as many reads as `fasterq-dump` wrote (SRA input only), and fastp must receive as many reads as cutadapt passed on. A count that cannot be found is also an error.

The filter values are unchanged: average quality 15 (`-e`), quality trimming from both ends at 15 (`-5 -3 --cut_mean_quality`), minimum length 30 (`-l`), and `--trim_left`/`--trim_right` (`-f`/`-t`). Quality trimming also passes `-W 1`, which removes one base at a time like PRINSEQ's `-trim_qual_window 1`; at fastp's default window of 4 the window mean lets one bad base take three good ones, which pushed a fifth of a low-quality run below the length cutoff. Three things do differ from the PRINSEQ behavior:

+ **Low complexity.** PRINSEQ used `-lc_method entropy -lc_threshold 60`, the Shannon entropy of trinucleotide counts in a sliding window. fastp's `-y` filter, at its default threshold of 30, instead requires 30% of bases to differ from the next base. It does not remove short tandem repeats such as `ATATAT`, which the entropy filter did. Contigs are still entropy-filtered later by `entropy.pl -m 65`.
+ **N bases.** PRINSEQ used `-ns_max_p 5`, a maximum of 5% N bases. fastp's `-n 5` is a maximum count of 5 N bases, so for short reads it is slightly more permissive.
+ **Per-base quality.** fastp always applies `-q 15 -u 40`, discarding a read when over 40% of its bases fall below Q15. PRINSEQ had no equivalent filter.


# Docker

You can test pickaxe using the Docker image if you do not have any of the required databases or dependencies installed. First install Docker on your system and build the pickaxe image:

`docker build -t pickaxe .`

Then enter the `t` directory and follow the instructions in `t/README.md`



