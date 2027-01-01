# Testing Pickaxe

## Test of pickaxe_status.R

`t/test_pickaxe_status.sh` runs `bin/pickaxe_status.R` on fake sample folders and compares the table with the expected one. It runs on any machine that has the R packages the script uses; it needs no databases and does not run the pipeline. It prints `PASS`, or one `FAIL: ...` line per failed check, the folder with the test files and logs, and exits 1.

The job output in the fake samples is modeled on real messages. If you change the messages in `pickaxe.job`, update this test and `pickaxe_status.R` too.

## Test of the Slurm node lines

`t/test_prefer.sh` checks which `--constraint` and `--prefer` lines `pickaxe.pl` writes to the job file. It uses a fake `sbatch`, so it submits nothing; it needs annotater's lib on `PERL5LIB`. It prints `PASS`, or one `FAIL: ...` line per failed check and the folder with the test files and logs, and exits 1.

## Test of the temporary files and restarts

`t/test_scratch.sh` checks which temporary files `pickaxe.job` puts in `$SLURM_SCRATCH`, and where a second run starts after a job failed in preprocessing, on the first or second subtraction index, or after subtraction. It also checks that the job stops when preprocessing sees fewer reads than the download reported, and that the reads survive when the preprocessing okfile cannot be written. It runs `pickaxe.pl --shell` with the real `subxpipeline.pl` and fake versions of the other tools, so it needs no databases and submits nothing; it needs annotater's lib on `PERL5LIB`. It prints `PASS`, or one `FAIL: ...` line per failed check and the folder with the test files and logs, and exits 1.

## Test of restarts after assembly

`t/test_restart.sh` checks that a job can be restarted after megahit was interrupted, after RepeatMasker exited without output, or after an okfile could not be written in the steps from RepeatMasker on. It also checks that contigs go on unmasked only if RepeatMasker reported no repeats or `--skip_repeatmasker` is in effect. It runs `pickaxe.pl --shell` with fake tools, so it needs no databases and submits nothing; it needs annotater's lib on `PERL5LIB`. It prints `PASS`, or one `FAIL: ...` line per failed check and the folder with the test files and logs, and exits 1.

## Fast test on HTC

`t/fasttest.sh` runs every pipeline step (preprocessing, two-index subtraction, virus mapping, megahit assembly, RepeatMasker, filters, annotater BLAST with local taxonomy) on the 10k-read sample in under a minute. It adds one adapter-only read, to check that `cutadapt -m 1` drops it and that `RawReads` still counts it (10001). It uses small references on `/vast/uchandran/pgc92/refs` (fast storage) instead of the full set on `/ix/jpipas`; each subfolder there has a README describing how it was built.

```
t/fasttest.sh            # output in t/fasttest_YYYYmmdd_HHMMSS/
t/fasttest.sh OUTDIR     # OUTDIR must not exist yet
```

The script sources `local/environment.txt`, sets `BOWTIE2_INDEXES`, `BLASTDB`, `TAXASQL`, `NAMESDMP` and `NODESDMP` to the `/vast` copies, puts the `/vast` RepeatMasker first on `PATH`, and submits two Slurm jobs to AMD nodes (the pipeline job through `pickaxe.pl`'s default `--constraint amd`, the report job with `sbatch --constraint=amd`):

1. the pipeline job (log: `SRR11074364_.pickaxe/pickaxe.job.SRR11074364_.out`)
2. a report job that starts after the pipeline job succeeds (`--dependency=afterok`), loads `samtools/1.14` and `blast-plus/2.13.0`, and runs `pickaxe.pl --collate both`, `--extendcontigs` and `--stats` (log: `reports.out`)

The report job ends with a check: BK polyomavirus (`NC_001538`) must be in the pipeline job's `virus_report.tsv`, `report_BLAST.tsv` and `report_ViralRefSeq.tsv`, and the contig extension BLAST must have produced output. It also deletes `virus_report.tsv` and runs `--collate virus --force`, which must make the same `report_ViralRefSeq.tsv` and leave `report_BLAST.tsv` in place. It prints `FASTTEST PASS`, or one `FASTTEST FAIL: ...` line per failed check and exits 1.

## Full test

Testing pickaxe using default parameters with the commands below requires the following
- 1) ref_viruses_rep_genomes bowtie2 index and the ref_viruses_rep_genomes.fa file used to create the index. These files need to be in the folder specified by the environment variable 'BOWTIE2_INDEXES'
- 2) ref_viruses_rep_genomes blast database
- 3) the NCBI taxonomy database built by the `taxonomizr` R package
Note: add --shell parameter to run without submitting a SLURM sbatch job

```
pickaxe.pl --rm_default_index SRR11074364_
pickaxe.pl --collate both SRR11074364_
pickaxe.pl --extendcontigs SRR11074364_
pickaxe.pl --stats SRR11074364_
```

# Running Pickaxe with Docker

Build the docker image by running `docker build -t pickaxe .` in the top-level directory of this repository. Then in this directory, run the following commands to download the NCBI refseq virus Blast database and to build a small Bowtie2 index of 3 virus sequences:

```
mkdir -p refs && cd refs
wget https://ftp.ncbi.nlm.nih.gov/blast/db/ref_viruses_rep_genomes.tar.gz
tar xvzf ref_viruses_rep_genomes.tar.gz 
blastdbcmd -entry NC_001538.1,NC_001669.1,NC_001699.1 -db ref_viruses_rep_genomes > ref_viruses_rep_genomes.fa
bowtie2-build -f ref_viruses_rep_genomes.fa ref_viruses_rep_genomes
export BLASTDB=$(pwd -P)
export BOWTIE2_INDEXES=$(pwd -P)
cd ..
```

Afterwards, run the docker command below to align the reads against the 3 virus sequences, assemble contigs, and Blast the contigs against the NCBI viral refseq Blast database. If you do not have a local NCBI taxonomy database, add the `--remotetax` parameter which will obtain taxonomy info from NCBI.

```
docker run -w $(pwd) \
-v $(pwd):$(pwd) \
-v /PATH/TO/TAXONOMYDIR:/PATH/TO/TAXONOMYDIR \
-e TAXASQL=/PATH/TO/TAXONOMYDIR/accessionTaxa.sql \
-e NAMESDMP=/PATH/TO/TAXONOMYDIR/names.dmp \
-e NODESDMP=/PATH/TO/TAXONOMYDIR/nodes.dmp \
-e BLASTDB="$BLASTDB" \
-e BOWTIE2_INDEXES="$BOWTIE2_INDEXES" \
pickaxe pickaxe.pl --shell --assembler megahit --rm_default_index SRR11074364_
```

Then run the following docker command to generate the BLAST and ViralRefSeq reports:

`docker run -w $(pwd) -v $(pwd):$(pwd) -e BOWTIE2_INDEXES="$BOWTIE2_INDEXES" pickaxe pickaxe.pl --collate both SRR11074364_`

And finally run these two commands to extend the contigs and obtain stats about the analysis

```
docker run -v $(pwd):$(pwd) -w $(pwd) pickaxe pickaxe.pl --extendcontigs SRR11074364_
docker run -v $(pwd):$(pwd) -w $(pwd) pickaxe pickaxe.pl --stats SRR11074364_
```

