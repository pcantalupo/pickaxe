#!/bin/bash
# Fast end-to-end PICKAXE test: runs every pipeline step on 10k reads, using small
# references on /vast (fast storage) instead of the full set on /ix/jpipas (slow NFS).
# Submits two Slurm jobs to AMD nodes: the pipeline, then (after it succeeds) the reports
# (--collate both, --extendcontigs, --stats) and a pass/fail check. Run it from a login shell on HTC.
#
# Usage: t/fasttest.sh [OUTDIR]     (default: t/fasttest_YYYYmmdd_HHMMSS)

here=$(cd "$(dirname "$0")" && pwd)

# PICKAXE + annotater PATH/PERL5LIB/modules. Sourced before 'set -e' because its
# 'module load' returns 1 on an Lmod dependency warning even though the load works.
. "$here/../local/environment.txt" > /dev/null

set -euo pipefail

refs=/vast/uchandran/pgc92/refs
out=${1:-$here/fasttest_$(date +%Y%m%d_%H%M%S)}

if [[ -e "$out" ]]; then
    echo "ERROR: $out already exists; pick a new OUTDIR so old okfiles are not reused"
    exit 1
fi

# point every reference at the /vast copies
export PATH=$refs/RepeatMasker:$PATH
export BOWTIE2_INDEXES=$refs/bowtie2
export BLASTDB=$refs/blast
export TAXASQL=$refs/taxonomy/accessionTaxa.sql
export NAMESDMP=$refs/taxonomy/names.dmp
export NODESDMP=$refs/taxonomy/nodes.dmp

mkdir -p "$out"
ln -s "$here/SRR11074364_1_5k.fastq" "$here/SRR11074364_2_5k.fastq" "$out/"
# one read that is only adapter: it trims to nothing, so cutadapt -m 1 must drop it and RawReads must still count it
printf '@adapter_only\nAGATCGGAAGAGCACACGTCTGAACTCCAGTCA\n+\nFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF\n' > "$out/SRR11074364_3_adapter_only.fastq"
cd "$out"

opts=(--config "$here/pickaxe.config" --annotconf "$here/annotater.config"
      --virusindex Polyomaviridae --virusfasta Polyomaviridae.fa)

# 1. pipeline job
submit=$(pickaxe.pl --walltime 0:30:00 --cpus 6 --assembler megahit "${opts[@]}" \
    --rm_default_index --subx Homo_sapiens.GRCh37.74.ncrna --subx hepb \
    SRR11074364_)
echo "$submit"
jobid=$(grep -oE '[0-9]+$' <<< "$submit")

# 2. report job: runs after the pipeline job succeeds; collate/extendcontigs/stats run inside
#    pickaxe.pl (not via sbatch) and need samtools and blastn, so they go in their own job
sbatch --dependency=afterok:"$jobid" --kill-on-invalid-dep=yes --job-name=fasttest.reports --time=0:30:00 -c 2 --constraint=amd \
    --output="$out/reports.out" <<EOF
#!/bin/bash
module purge
module load samtools/1.14 blast-plus/2.13.0
cd "$out"
fail=0
grep -q NC_001538 SRR11074364_.pickaxe/virus_report.tsv || { echo "FASTTEST FAIL: NC_001538 not in the job's virus_report.tsv"; fail=1; }
pickaxe.pl ${opts[*]} --collate both SRR11074364_
# without virus_report.tsv, as in samples from older versions, collate must make the same report and keep report_BLAST.tsv
sort report_ViralRefSeq.tsv > from_job.txt
rm SRR11074364_.pickaxe/virus_report.tsv
pickaxe.pl ${opts[*]} --collate virus --force SRR11074364_
sort report_ViralRefSeq.tsv | cmp - from_job.txt || { echo "FASTTEST FAIL: report_ViralRefSeq.tsv differs when collate makes virus_report.tsv"; fail=1; }
test -s SRR11074364_.pickaxe/virus_report.tsv || { echo "FASTTEST FAIL: collate did not save virus_report.tsv"; fail=1; }
pickaxe.pl ${opts[*]} --extendcontigs SRR11074364_
pickaxe.pl ${opts[*]} --stats SRR11074364_ | tee stats.tsv

# self-check: BK polyomavirus (NC_001538) in both reports, and the contig extension BLAST ran.
# report_ViralRefSeq.tsv drops the accession version; seqlength.tsv is legitimately empty when no contig extends.
grep -q NC_001538 report_BLAST.tsv || { echo "FASTTEST FAIL: NC_001538 not in report_BLAST.tsv"; fail=1; }
grep -q NC_001538 report_ViralRefSeq.tsv || { echo "FASTTEST FAIL: NC_001538 not in report_ViralRefSeq.tsv"; fail=1; }
grep -q . SRR11074364_.pickaxe/extendedcontigs/*.ext1.blast.tsv || { echo "FASTTEST FAIL: no extension BLAST output in extendedcontigs/"; fail=1; }
# the adapter-only read: dropped by cutadapt, still counted in RawReads (10,000 reads + 1)
grep -qE 'Reads that were too short: +[1-9]' SRR11074364_.pickaxe/cutadapt.log || { echo "FASTTEST FAIL: cutadapt -m 1 did not drop the adapter-only read"; fail=1; }
grep -qP '^SRR11074364_\t10001\t' stats.tsv || { echo "FASTTEST FAIL: RawReads is not 10001"; fail=1; }
if [[ \$fail == 1 ]]; then
    exit 1
fi
echo "FASTTEST PASS"
EOF

echo "Output: $out  (pipeline log: SRR11074364_.pickaxe/pickaxe.job.SRR11074364_.out, reports log: reports.out)"
