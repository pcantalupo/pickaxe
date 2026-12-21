#!/bin/bash
# Test bin/pickaxe_status.R on fake sample folders. Needs only the R packages that the script uses.
# Prints PASS and deletes its temp folder, or prints each failure, keeps the folder and exits 1.
#
# Usage: t/test_pickaxe_status.sh

here=$(cd "$(dirname "$0")" && pwd)
script=$here/../bin/pickaxe_status.R
tmp=$(mktemp -d /tmp/pickaxe_status_test.XXXXXX)
cd "$tmp" || exit 1
fail=0

#### Fake samples ####

# zeta_: FASTQ sample that finished. Its subx and annotater_config have no label, so the full text is shown
mkdir -p zeta_.pickaxe/okfiles zeta_.pickaxe/annotator
touch zeta_.pickaxe/okfiles/{0_downloading_data,12_annotater}.OK zeta_.pickaxe/pickaxe.OK
touch zeta_.pickaxe/{unmapped.fq.gz,kv.vrs.hg19.bam,assembly.RM.fa,assembly.ra.tsv}
touch zeta_.pickaxe/annotator/{ann.wTax.BE.report.txt,version.txt}
printf '%s\n' '-exec blastn -db nt' '-exec diamond -d nr' > zeta_.pickaxe/annotator/annotater.config
{
    printf 'SLURM_JOBID: 103\n'
    printf "360797617 FASTQ reads\n"
    printf 'Bowtie2 index version information (index, numseqs, date, filesize)\n'
    printf '/refs/ucsc_genes_hg38\t104178\t10/29/2014\t86244807\n'
    printf '/refs/hepb\t10\t07/16/2022\t4096\n'
    printf 'Subtraction pipeline results:\nucsc_genes_hg38\t100\t90\t10\nhepb\t10\t1\t9\n'
    printf 'Pipeline ended with message: all steps finished\n'
} > zeta_.pickaxe/pickaxe.job.zeta_.out

# SRR9: running the annotater, so version.txt exists but not the BE report. Step 11 must rank above step 9, and
# harmless 'error' text must be ignored
mkdir -p SRR9/okfiles SRR9/annotator
touch SRR9/okfiles/{1_extract_unmapped_reads,9_repeat_sorter,11_filter_low_entropy_contigs}.OK SRR9/annotator/version.txt
printf '%s\n' 'SLURM_JOBID: 101' '10000 FASTQ reads' 'No. of allowed errors:' \
    'Opening the input file... Error: Error detecting input file format. Input file seems to be empty.' \
    > SRR9/pickaxe.job.SRR9.out
# the values behind the labels human_v1 and human_nt_nr_virus in assets/status_labels.tsv
printf '/refs/%s\t100\t07/16/2022\t4096\n' refseq.human.rna ucsc_genes_hg38 NT_rRNA Homo_sapiens.GRCh37.74.ncrna \
    GCF_000001405.39_top_level >> SRR9/pickaxe.job.SRR9.out
printf '%s\n' '-exec blastn -db GCF_000001405.39_top_level -qc 50 -pid 80 -lcase_masking -max_target_seqs 2' \
    '-exec blastn -db nt -qc 50 -pid 80' '-exec diamond -type blastx -d /ix/jpipas/pgc92/refs/blast/nr' \
    '-exec tblastx -db ref_viruses_rep_genomes' > SRR9/annotator/annotater.config

# SRR5: failed midway
mkdir -p SRR5/okfiles
touch SRR5/okfiles/3_preprocess_fastq.OK
echo 'ERROR: Step 4 failed with error code 1' > SRR5/pickaxe.job.SRR5.out

# SRR7: ran out of memory before any step finished. Only the 'ERROR: ' line is shown, not the Slurm message
mkdir -p SRR7/okfiles
printf '%s\n' 'SLURM_JOBID: 102' 'ERROR: Step 0 failed with error code 1' \
    'slurmstepd: error: Detected 1 oom_kill event in StepId=1.batch.' > SRR7/pickaxe.job.SRR7.out

# b.bam: BAM sample that hit the time limit, so the Slurm message is the only error
mkdir -p b.bam.pickaxe/okfiles
touch b.bam.pickaxe/okfiles/2_samtools_stats.OK
printf '%s\n' '100 + 0 in total (QC-passed reads + QC-failed reads)' \
    'slurmstepd: error: *** JOB 1 ON n1 CANCELLED AT 2026-12-17T11:03:35 DUE TO TIME LIMIT ***' \
    > b.bam.pickaxe/pickaxe.job.b.bam.out

# alpha: never started, so it has no folder

# not in alphabetical order, to check that the input order is kept
printf '%s\n' '# comment' zeta_ SRR9 '' SRR5 SRR7 b.bam alpha > aid.txt
touch empty.txt

tr '|' '\t' > expected.tsv <<'EOF'
aid|jobid|state|num_reads|last_step|pipeline_ended|job_output|flagstat|subx|unmapped.fq.gz|kv.vrs.hg19.bam|raw_contigs|relative_abundance|annotater_version|annotater_config|annotater_BE_report|time_limit|time|cpus|req_mem|node
zeta_|103|COMPLETED|360.8M|done|all steps finished|TRUE|FALSE|ucsc_genes_hg38; hepb|TRUE|TRUE|TRUE|TRUE|TRUE|-exec blastn -db nt; -exec diamond -d nr|TRUE|2-00:00:00|21:04:33|12|96000M|n3
SRR9|101|RUNNING|0.0M|11_filter_low_entropy_contigs|NA|TRUE|FALSE|human_v1|FALSE|FALSE|FALSE|FALSE|TRUE|human_nt_nr_virus|FALSE|2-00:00:00|05:00:00|12|96000M|n1
SRR5|NA|NA|NA|3_preprocess_fastq; ERROR: Step 4 failed with error code 1|NA|TRUE|FALSE|NA|FALSE|FALSE|FALSE|FALSE|FALSE|NA|FALSE|NA|NA|NA|NA|NA
SRR7|102|OUT_OF_MEMORY|NA|ERROR: Step 0 failed with error code 1|NA|TRUE|FALSE|NA|FALSE|FALSE|FALSE|FALSE|FALSE|NA|FALSE|2-00:00:00|02:39:25|12|96000M|n2
b.bam|NA|NA|NA|2_samtools_stats; slurmstepd: error: *** JOB 1 ON n1 CANCELLED AT 2026-12-17T11:03:35 DUE TO TIME LIMIT ***|NA|TRUE|TRUE|NA|FALSE|FALSE|FALSE|FALSE|FALSE|NA|FALSE|NA|NA|NA|NA|NA
alpha|NA|NA|NA|TBD|NA|FALSE|FALSE|NA|FALSE|FALSE|FALSE|FALSE|FALSE|NA|FALSE|NA|NA|NA|NA|NA
EOF

# fake sacct: answers only for the three job IDs in the job output, in another order than the samples
mkdir bin
cat > bin/sacct <<'EOF'
#!/bin/bash
[[ " $* " == *" -j 103,101,102 "* ]] || { echo "unexpected sacct arguments: $*" >&2; exit 1; }
echo '101|RUNNING|2-00:00:00|05:00:00|12|96000M|n1'
echo '102|OUT_OF_MEMORY|2-00:00:00|02:39:25|12|96000M|n2'
echo '103|COMPLETED|2-00:00:00|21:04:33|12|96000M|n3'
EOF
chmod 755 bin/sacct
export PATH=$tmp/bin:$PATH

#### Runs ####

# 1. sample file, --verbose: the full table
"$script" --aidfile aid.txt --outfile verbose.tsv --verbose > verbose.log 2>&1 || { echo "FAIL: --verbose run exited with an error"; fail=1; }
diff expected.tsv verbose.tsv || { echo "FAIL: verbose.tsv differs from expected.tsv"; fail=1; }
[[ -s verbose.xlsx ]] || { echo "FAIL: verbose.xlsx was not written"; fail=1; }
unzip -p verbose.xlsx xl/workbook.xml | grep -q 'name="labels"' || { echo "FAIL: verbose.xlsx has no labels sheet"; fail=1; }

# 2. piped samples, no --verbose: the same table without flagstat (column 8)
cut -f 1-7,9- expected.tsv > expected.piped.tsv
cat aid.txt | "$script" --outfile piped.tsv > piped.log 2>&1 || { echo "FAIL: piped run exited with an error"; fail=1; }
diff expected.piped.tsv piped.tsv || { echo "FAIL: piped.tsv differs from expected.piped.tsv"; fail=1; }

# 3. missing sample file: an error
"$script" --aidfile missing.txt --outfile missing.tsv > missing.log 2>&1 && { echo "FAIL: no error for a missing sample file"; fail=1; }
grep -q 'file not found: missing.txt' missing.log || { echo "FAIL: wrong message for a missing sample file"; fail=1; }

# 4. empty sample file: an error
"$script" --aidfile empty.txt --outfile empty.tsv > empty.log 2>&1 && { echo "FAIL: no error for an empty sample file"; fail=1; }
grep -q 'no samples found in empty.txt' empty.log || { echo "FAIL: wrong message for an empty sample file"; fail=1; }

# 5. only a sample that never started, so no label is used: still works
echo alpha | "$script" --outfile nolabel.tsv > nolabel.log 2>&1 || { echo "FAIL: run without labels exited with an error"; fail=1; }
[[ -s nolabel.xlsx ]] || { echo "FAIL: nolabel.xlsx was not written"; fail=1; }

if [[ $fail == 1 ]]; then
    echo "Test files and logs: $tmp"
    exit 1
fi
rm -rf "$tmp"
echo "PASS"
