#!/bin/bash
# Summarize the progress of a batch of pickaxe samples. Run it from the folder where pickaxe.pl was run.
# Usage: pickaxe_status.sh [-a SAMPLEFILE]    (default: samples piped to stdin, else aid.txt)
#        head -n 20 aids.txt | pickaxe_status.sh

AID=""
while getopts ":a:" opt; do
    case $opt in
        a)
            AID=$OPTARG
            ;;
        *)
            echo "Usage: pickaxe_status.sh [-a SAMPLEFILE]" >&2
            exit 1
            ;;
    esac
done

if [[ -z $AID ]]; then
    if [[ -p /dev/stdin ]]; then
        AID=/dev/stdin
    else
        AID="aid.txt"
    fi
fi

# skip comments and empty lines, like pickaxe.pl does
mapfile -t aids < <(grep -vE '^#|^$' "$AID")
if [[ ${#aids[@]} -eq 0 ]]; then
    echo "ERROR: no samples found in '$AID'" >&2
    exit 1
fi

dirs=()    # output folder of each sample
logs=()    # job output files that exist
for a in "${aids[@]}"; do
    dir=$a
    if [[ -d $a.pickaxe ]]; then    # BAM and FASTQ samples
        dir=$a.pickaxe
    fi
    dirs+=("$dir")
    if [[ -e $dir/pickaxe.job.$a.out ]]; then
        logs+=("$dir/pickaxe.job.$a.out")
    fi
done

# last finished step of each sample: TBD, <N>_<step> or done
function last_step () {
    local dir step
    for dir in "${dirs[@]}"; do
        if [[ -e $dir/pickaxe.OK ]]; then
            echo "done"
        else
            step=$(ls "$dir/okfiles" 2> /dev/null | sort -n | tail -n 1)
            step=${step%.OK}
            echo "${step:-TBD}"
        fi
    done
}

# number of samples that have file $1 in their output folder; $2 is the label
function count_file () {
    local dir n=0
    for dir in "${dirs[@]}"; do
        if [[ -e $dir/$1 ]]; then
            n=$((n+1))
        fi
    done
    printf "%i\t%s\n" "$n" "$2"
}

# number of samples whose job output contains $1; $2 is the label
# /dev/null keeps grep from reading stdin when there are no job output files
function count_log () {
    printf "%i\t%s\n" "$(grep -l -- "$1" /dev/null "${logs[@]}" | wc -l)" "$2"
}

echo "Number of aids"
printf "%i\t%s\n\n" "${#aids[@]}" "$AID"

echo "Last finished step"
last_step | sort | uniq -c | sort -nr
echo

echo "'Pipeline ended' message"
grep -h 'Pipeline ended' /dev/null "${logs[@]}" | sort | uniq -c | sort -nr
echo

printf "%i\tjob output\n" "${#logs[@]}"
count_log ' in total ' "samtools flagstat (BAM input only)"
count_log ucsc_genes_hg38 "default subx (ucsc_genes_hg38)"
count_file unmapped.fq.gz unmapped.fq.gz
count_file kv.vrs.hg19.bam kv.vrs.hg19.bam
count_file assembly.RM.fa "raw contigs"
count_file assembly.ra.tsv "relative abundance"
count_file annotator/ann.wTax.BE.report.txt "annotator BE report"
echo

echo "Searches in annotater config"
for dir in "${dirs[@]}"; do
    grep -hs '^-exec' "$dir"/annotator/*conf*
done | sort | uniq -c
echo

count_file annotator/version.txt version.txt
