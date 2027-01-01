#!/bin/bash
usage() {
    cat <<'EOF'
Test that a job which fails from the assembly step on can be restarted, and that contigs are never passed on
unmasked when RepeatMasker failed. Runs pickaxe.pl --shell with fake tools, so it needs no databases and submits
nothing. Needs annotater's lib on PERL5LIB.
Prints PASS and deletes its temp folder, or prints each failure, keeps the folder and exits 1.

Usage: t/test_restart.sh [-h|--help]

  -h, --help    show this help
EOF
}
while [[ $# -gt 0 ]]; do
    case "$1" in
        -h|--help) usage; exit 0 ;;
        *) echo "ERROR: unknown option $1" >&2; usage >&2; exit 2 ;;
    esac
done

here=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d /tmp/pickaxe_restart_test.XXXXXX)
cd "$tmp" || exit 1
fail=0

# the job calls 'module load', which would put the real tools ahead of the fake ones
unset BASH_ENV SLURM_SCRATCH
module() { :; }
export -f module

#### Fake tools ####
mkdir bin
for p in cutadapt fastp bowtie2 samtools blastn bowtie2-inspect; do
    printf '#!/bin/bash\n:\n' > "bin/$p"
done
# like the real tool, refuses an output folder that exists
cat > bin/megahit <<'EOF'
#!/bin/bash
if [[ $1 == -v ]]; then echo "MEGAHIT v1.2.9"; exit; fi
if [[ -e megahit_out ]]; then echo "Output directory megahit_out already exists" >&2; exit 1; fi
mkdir megahit_out
printf '>c1\nACGTACGT\n' > megahit_out/final.contigs.fa
EOF
# RM_MODE: masked (default), norepeats (only says so in .out, like the real tool), or nooutput (exits 0 without
# .masked, as over a disk quota). The preflight runs perl -c on it, so it must be perl
cat > bin/RepeatMasker <<'EOF'
#!/usr/bin/env perl
if ($ARGV[0] eq '-v') { print "RepeatMasker version 4.0.7\n"; exit 0 }
my $file = $ARGV[-1];
my $mode = $ENV{RM_MODE} || 'masked';
open(my $in, '<', $file) or die "cannot read file $file\n";
if ($mode eq 'masked') {
    open(my $out, '>', "$file.masked");
    while (<$in>) { print {$out} (/^>/ ? $_ : lc($_)) }
} elsif ($mode eq 'norepeats') {
    open(my $out, '>', "$file.out");
    print $out "There were no repetitive sequences detected in $file\n";
}
EOF
# called with -f FILE: pass the sequences on
for p in RepeatSorter.pl getseqs_minlength.pl entropy.pl; do
    cat > "bin/$p" <<'EOF'
#!/usr/bin/env perl
while (@ARGV and $ARGV[0] ne '-f') { shift }
open(my $in, '<', $ARGV[1]) or die "cannot read $ARGV[1]\n";
print while <$in>;
EOF
done
printf '#!/usr/bin/env perl\nprint "c1\\t1\\n";\n' > bin/relabundance.pl
printf '#!/usr/bin/env perl\nmkdir "annotator";\n' > bin/Reann.pl
chmod 755 bin/*
export PATH=$tmp/bin:$here/../bin:$PATH
export PERL5LIB=$here/../lib:$PERL5LIB
export BOWTIE2_INDEXES=$tmp
touch virus.1.bt2     # only checked for existence

# sample ID: a sample folder whose steps 0-5 are done
sample() {
    mkdir -p "$1/okfiles"
    touch "$1"/okfiles/{0_downloading_data,1_extract_unmapped_reads,2_samtools_stats,3_preprocess_fastq,4_subx_pipeline,5_mapping_to_reference_sequences}.OK
    printf '@r1\nACGT\n+\nIIII\n' | gzip > "$1/unmapped.fq.gz"
}
# run ID [OPTION...]
run() {
    local id=$1
    shift
    "$here/../pickaxe.pl" --shell --jobsdir "$here/.." --config "$here/pickaxe.config" \
        --annotconf "$here/annotater.config" --virusindex virus --remotetax --assembler megahit \
        --rm_default_index "$@" "$id" > "$id.log" 2>&1
}
# check MESSAGE COMMAND...: the command must succeed
check() {
    local message=$1
    shift
    "$@" || { echo "FAIL: $message"; fail=1; }
}

#### Samples ####

# 1. nothing fails: the masked contigs are kept
sample SRR000001
run SRR000001
check "no failure: did not finish" test -e SRR000001/pickaxe.OK
check "no failure: contigs not masked" grep -q acgt SRR000001/assembly.RM.fa

# 2. RepeatMasker finds no repeats: the contigs go on unchanged
sample SRR000002
RM_MODE=norepeats run SRR000002
check "no repeats: did not finish" test -e SRR000002/pickaxe.OK
check "no repeats: no contigs" grep -q ACGT SRR000002/assembly.RM.fa

# 3. RepeatMasker exits 0 without output: stop, and mask on the restart
sample SRR000003
RM_MODE=nooutput run SRR000003
check "no RepeatMasker output: finished with unmasked contigs" test ! -e SRR000003/pickaxe.OK
run SRR000003
check "no RepeatMasker output: restart did not finish" test -e SRR000003/pickaxe.OK
check "no RepeatMasker output: contigs not masked after the restart" grep -q acgt SRR000003/assembly.RM.fa

# 4. megahit was interrupted: its output folder must not block the restart
sample SRR000004
mkdir SRR000004/megahit_out
run SRR000004
check "interrupted megahit: restart did not finish" test -e SRR000004/pickaxe.OK

# 5. the okfile cannot be written (a dangling link, so 'touch' fails): stop before deleting the step's input
for step in 8_repeat_masker 10_filter_short_contigs 11_filter_low_entropy_contigs 12_annotater; do
    id=SRR0001${step%%_*}
    for rm_option in "" --skip_repeatmasker; do
        rm -rf "$id"
        sample "$id"
        ln -s "$tmp/missing/okfile" "$id/okfiles/$step.OK"
        run "$id" $rm_option
        check "okfile $step $rm_option: job went on" test ! -e "$id/pickaxe.OK"
        rm "$id/okfiles/$step.OK"
        run "$id" $rm_option
        check "okfile $step $rm_option: restart did not finish" test -e "$id/pickaxe.OK"
    done
done

if [[ $fail == 1 ]]; then
    echo "Test files and logs: $tmp"
    exit 1
fi
rm -rf "$tmp"
echo "PASS"
