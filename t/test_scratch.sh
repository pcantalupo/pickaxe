#!/bin/bash
# Test where pickaxe.job puts its large temporary files, and where a rerun starts after a failed job. Runs
# pickaxe.pl --shell with the real subxpipeline.pl and fake tools, so it needs no databases and submits nothing.
# Needs annotater's lib on PERL5LIB.
# Prints PASS and deletes its temp folder, or prints each failure, keeps the folder and exits 1.
#
# Usage: t/test_scratch.sh

here=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d /tmp/pickaxe_scratch_test.XXXXXX)
cd "$tmp" || exit 1
fail=0

# the job calls 'module load', which would put the real tools ahead of the fake ones
unset BASH_ENV
module() { :; }
export -f module

#### Fake tools ####
mkdir bin
for p in relabundance.pl RepeatSorter.pl getseqs_minlength.pl entropy.pl Reann.pl; do
    printf '#!/usr/bin/env perl\n1;\n' > "bin/$p"
done
printf '#!/bin/bash\nexit 1\n' > bin/RepeatMasker
# writes one read per file to the -O folder and the read count to stderr, like the real tool; SRR000007 is paired,
# and SRR000010 loses a read: it reports 2 but writes 1
cat > bin/fasterq-dump <<'EOF'
#!/bin/bash
echo "fake download"
id=${@: -1}
out=.
while [[ $# -gt 0 ]]; do
    if [[ $1 == -O ]]; then out=$2; fi
    shift
done
if [[ $id == SRR000007 ]]; then
    printf '@r1\nACGT\n+\nIIII\n' > "$out/${id}_1.fastq"
    printf '@r2\nACGT\n+\nIIII\n' > "$out/${id}_2.fastq"
    echo "reads written   : 2" >&2
else
    printf '@r1\nACGT\n+\nIIII\n' > "$out/$id.fastq"
    if [[ $id == SRR000010 ]]; then echo "reads written   : 2" >&2; else echo "reads written   : 1" >&2; fi
fi
EOF
cat > bin/cutadapt <<'EOF'
#!/bin/bash
if [[ $1 == --version ]]; then echo 5.1; exit; fi
ls "$(dirname "${@: -1}")" > cutadapt_saw.txt     # files next to temp.fastq when preprocessing starts
n=$(grep -c '^@r' "${@: -1}")
echo "Total reads processed:      $n" >&2
echo "Reads written (passing filters):      $n (100.0%)" >&2
cat "${@: -1}"
EOF
# called as: fastp --stdin -o OUTFILE.gz ...
cat > bin/fastp <<'EOF'
#!/bin/bash
if [[ $1 == --version ]]; then echo "fastp 1.0.1"; exit; fi
gzip -c > "$3"
gunzip -c "$3" | grep -c '^@r' | sed 's/^/"total_reads":/' > fastp.json
EOF
printf '#!/bin/bash\necho Sequence-1\n' > bin/bowtie2-inspect
# Subtraction: no read aligns, and the "SAM" is the reads themselves. Fails on the index named in FAIL_INDEX.
# Step 5 (--no-unal) always fails, which ends the job there
cat > bin/bowtie2 <<'EOF'
#!/bin/bash
if [[ $1 != --very-sensitive ]]; then exit 1; fi
while [[ $# -gt 0 ]]; do
    if [[ $1 == -x ]]; then index=$(basename "$2"); fi
    if [[ $1 == -U ]]; then reads=$2; fi
    shift
done
if [[ $index == "$FAIL_INDEX" ]]; then echo "fake bowtie2 error" >&2; exit 3; fi
gunzip -cf "$reads"
echo "1 reads; of these:" >&2
echo "    1 (100.00%) aligned 0 times" >&2
EOF
# called as: samtools fastq -f 4 SAM. Records the path of each SAM
cat > bin/samtools <<'EOF'
#!/bin/bash
if [[ $1 != fastq ]]; then exit 1; fi
echo "${@: -1}" >> sam_paths.txt
cat "${@: -1}"
EOF
chmod 755 bin/*
export PATH=$tmp/bin:$here/../bin:$PATH
export PERL5LIB=$here/../lib:$PERL5LIB
export BOWTIE2_INDEXES=$tmp
touch virus.1.bt2 idxa.1.bt2 idxb.1.bt2     # only checked for existence

# run SAMPLE: each job gets its own empty scratch folder, as under Slurm
run() {
    rm -rf "scratch_$1"
    mkdir "scratch_$1"
    SLURM_SCRATCH=$tmp/scratch_$1 run_noscratch "$1"
}
subx="--subx idxa --subx idxb"
run_noscratch() {
    "$here/../pickaxe.pl" --shell --jobsdir "$here/.." --config "$here/pickaxe.config" \
        --annotconf "$here/annotater.config" --virusindex virus --remotetax --skip_repeatmasker --exitsubx \
        --rm_default_index $subx "$1" > "$1.log" 2>&1
}
# check MESSAGE COMMAND...: the command must succeed
check() {
    local message=$1
    shift
    "$@" || { echo "FAIL: $message"; fail=1; }
}
no_large_files() { [[ -z $(find "$1" -name '*.fastq' -type f -o -name 'temp.*' -o -name '*.sam') ]]; }
reads() { [[ $(gunzip -c "$1/unmapped.fq.gz" | grep -c '^@r') == "$2" ]]; }

#### Samples ####
unset SLURM_SCRATCH

# 1. SRA download with scratch
run SRR000001
check "srr: did not finish" test -e SRR000001/pickaxe.OK
check "srr: wrong unmapped.fq.gz" reads SRR000001 1
check "srr: large files in the sample folder" no_large_files SRR000001
check "srr: raw FASTQ still on scratch" test ! -e scratch_SRR000001/SRR000001.fastq
check "srr: SAM files not on scratch" test "$(grep -c "^$tmp/scratch_SRR000001/subx.idx[ab].sam$" SRR000001/sam_paths.txt)" == 2

# 2. the last job died in preprocessing: its download is gone, so start again
mkdir -p SRR000002/okfiles
touch SRR000002/okfiles/{0_downloading_data,1_extract_unmapped_reads,2_samtools_stats}.OK
run SRR000002
check "died in preprocessing: no new download" grep -q "fake download" SRR000002/pickaxe.job.SRR000002.out
check "died in preprocessing: wrong unmapped.fq.gz" reads SRR000002 1

# 3. the last job died on the first index: start from the preprocessed reads, without a download
FAIL_INDEX=idxa run SRR000003
check "died on index 1: no error" grep -q "ERROR: Step 4 failed" SRR000003/pickaxe.job.SRR000003.out
check "died on index 1: no bowtie2 log" grep -q "fake bowtie2 error" SRR000003/subx.idxa.log
mv SRR000003/pickaxe.job.SRR000003.out first_SRR000003.out
run SRR000003
check "died on index 1: downloaded again" test -z "$(grep 'fake download' SRR000003/pickaxe.job.SRR000003.out)"
check "died on index 1: wrong unmapped.fq.gz" reads SRR000003 1

# 4. the last job died on the second index: the first one is not repeated either
FAIL_INDEX=idxb run SRR000004
check "died on index 2: no error" grep -q "ERROR: Step 4 failed" SRR000004/pickaxe.job.SRR000004.out
mv SRR000004/pickaxe.job.SRR000004.out first_SRR000004.out
run SRR000004
check "died on index 2: downloaded again" test -z "$(grep 'fake download' SRR000004/pickaxe.job.SRR000004.out)"
check "died on index 2: index 1 repeated" grep -q "skipping idxa, finished in an earlier run" SRR000004/pickaxe.job.SRR000004.out
check "died on index 2: wrong unmapped.fq.gz" reads SRR000004 1

# 5. subtraction finished in an earlier job: steps 0-4 are skipped
mkdir -p SRR000005/okfiles
touch SRR000005/okfiles/{0_downloading_data,1_extract_unmapped_reads,2_samtools_stats,3_preprocess_fastq,4_subx_pipeline}.OK
printf '@r1\nACGT\n+\nIIII\n' | gzip > SRR000005/unmapped.fq.gz
run SRR000005
check "subtraction done: downloaded again" test -z "$(grep 'fake download' SRR000005/pickaxe.job.SRR000005.out)"
check "subtraction done: did not reach step 5" grep -q "ERROR: Step 5 failed" SRR000005/pickaxe.job.SRR000005.out

# 6. local FASTQ, which is a symlink in the sample folder; the input must survive
printf '@r1\nACGT\n+\nIIII\n' > local.fastq
run local.fastq
check "fastq: wrong unmapped.fq.gz" reads local.fastq.pickaxe 1
check "fastq: large files in the sample folder" no_large_files local.fastq.pickaxe
check "fastq: input changed" test -s local.fastq

# 7. paired SRA run: two FASTQ files, deleted before preprocessing starts
run SRR000007
check "paired: wrong unmapped.fq.gz" reads SRR000007 2
check "paired: no temp.fastq at preprocessing" grep -q '^temp.fastq$' SRR000007/cutadapt_saw.txt
check "paired: raw FASTQ not deleted before preprocessing" test -z "$(grep '^SRR000007_' SRR000007/cutadapt_saw.txt)"

# 8. no scratch: everything stays in the sample folder, raw FASTQ included
run_noscratch SRR000008
check "no scratch: wrong unmapped.fq.gz" reads SRR000008 1
check "no scratch: raw FASTQ is gone" test -s SRR000008/SRR000008.fastq

# 9. no subtraction index: subxpipeline.pl only unzips and renames the preprocessed reads
subx="" run SRR000009
check "no index: wrong unmapped.fq.gz" reads SRR000009 1
check "no index: wrong read count" grep -q "^Total reads: 1$" SRR000009/pickaxe.job.SRR000009.out

# 10. preprocessing sees fewer reads than the download reported: stop instead of going on with partial data
run SRR000010
check "short download: no error" grep -q "ERROR: cutadapt read 1 reads but the download wrote 2" SRR000010/pickaxe.job.SRR000010.out
check "short download: preprocessing marked as done" test ! -e SRR000010/okfiles/3_preprocess_fastq.OK

# 11. no scratch, and the preprocessing okfile cannot be written (a dangling link, so 'touch' fails): the reads must survive
mkdir -p SRR000011/okfiles
ln -s "$tmp/missing/okfile" SRR000011/okfiles/3_preprocess_fastq.OK
run_noscratch SRR000011
check "preprocessing okfile: job went on" test ! -e SRR000011/pickaxe.OK
rm SRR000011/okfiles/3_preprocess_fastq.OK
run_noscratch SRR000011
check "preprocessing okfile: wrong unmapped.fq.gz after the restart" reads SRR000011 1

if [[ $fail == 1 ]]; then
    echo "Test files and logs: $tmp"
    exit 1
fi
rm -rf "$tmp"
echo "PASS"
