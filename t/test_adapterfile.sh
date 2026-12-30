#!/bin/bash
# Test which cutadapt options from --adapterfile reach pickaxe.job. Uses a fake sbatch, so nothing is submitted.
# Needs annotater's lib on PERL5LIB.
# Prints PASS and deletes its temp folder, or prints each failure, keeps the folder and exits 1.
#
# Usage: t/test_adapterfile.sh

here=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d /tmp/pickaxe_adapterfile_test.XXXXXX)
cd "$tmp" || exit 1
fail=0

mkdir bin
printf '#!/bin/bash\necho "Submitted batch job 1"\n' > bin/sbatch
chmod 755 bin/sbatch
export PATH=$tmp/bin:$PATH
export PERL5LIB=$here/../lib:$PERL5LIB
touch virus.1.bt2   # pickaxe.pl only checks that the index file exists

# run NAME [pickaxe.pl options]
run() {
    local name=$1
    shift
    touch "$name.fastq"
    "$here/../pickaxe.pl" --jobsdir "$here/.." --config "$here/pickaxe.config" \
        --annotconf "$here/annotater.config" --virusindex virus "$@" "$name.fastq" > "$name.log" 2>&1
}

# check NAME EXPECTED [pickaxe.pl options]: EXPECTED is the options as cutadapt gets them, one <word> each
check() {
    local name=$1 expected=$2
    shift 2
    run "$name" "$@" || { echo "FAIL: $name: pickaxe.pl exited with an error"; fail=1; }
    [[ -s $name.fastq.pickaxe/pickaxe.job ]] || { echo "FAIL: $name: no job file"; fail=1; return; }
    local ADAPTEROPTIONS got
    # set the variable with the job's own line, then split it like the cutadapt call does
    eval "$(grep '^ADAPTEROPTIONS=' "$name.fastq.pickaxe/pickaxe.job")"
    got=$(for word in $ADAPTEROPTIONS; do printf '<%s>' "$word"; done)
    [[ "$got" == "$expected" ]] || { echo "FAIL: $name: expected '$expected', got '$got'"; fail=1; }
}

# check_error NAME MESSAGE [pickaxe.pl options]
check_error() {
    local name=$1 message=$2
    shift 2
    run "$name" "$@" && { echo "FAIL: $name: pickaxe.pl did not stop"; fail=1; }
    grep -qF "$message" "$name.log" || { echo "FAIL: $name: no message '$message'"; fail=1; }
}

printf -- '-g AAGCAGTGG\n' > one.txt
printf -- '-g AAGCAGTGG\n\n  -a CCCATGTAC  \n-u 3\n\n' > several.txt
printf '\n  \n' > empty.txt

check none ""
check one "<-g><AAGCAGTGG>" --adapterfile one.txt
check several "<-g><AAGCAGTGG><-a><CCCATGTAC><-u><3>" --adapterfile several.txt
check_error empty "No cutadapt options in empty.txt" --adapterfile empty.txt
check_error missing "Can't open missing.txt" --adapterfile missing.txt

if [[ $fail == 1 ]]; then
    echo "Test files and logs: $tmp"
    exit 1
fi
rm -rf "$tmp"
echo "PASS"
