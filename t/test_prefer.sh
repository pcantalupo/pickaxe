#!/bin/bash
# Test which --constraint and --prefer lines pickaxe.pl writes to the job file. Uses a fake sbatch, so nothing is
# submitted. Needs annotater's lib on PERL5LIB.
# Prints PASS and deletes its temp folder, or prints each failure, keeps the folder and exits 1.
#
# Usage: t/test_prefer.sh

here=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d /tmp/pickaxe_prefer_test.XXXXXX)
cd "$tmp" || exit 1
fail=0
unset SBATCH_CONSTRAINT

# fake sbatch: with NO_TURIN=1 it rejects --prefer, like a cluster without a turin feature
mkdir bin
cat > bin/sbatch <<'EOF'
#!/bin/bash
if [[ "$NO_TURIN" == 1 && " $* " == *" --prefer=turin "* ]]; then
    echo "allocation failure: Invalid preferred feature specification" >&2
    exit 1
fi
echo "Submitted batch job 1"
EOF
chmod 755 bin/sbatch
export PATH=$tmp/bin:$PATH
export PERL5LIB=$here/../lib:$PERL5LIB
touch virus.1.bt2   # pickaxe.pl only checks that the index file exists

# check NAME EXPECTED [pickaxe.pl options]: EXPECTED is the constraint and prefer lines, joined by a space
check() {
    local name=$1 expected=$2
    shift 2
    touch "$name.fastq"
    "$here/../pickaxe.pl" --config "$here/pickaxe.config" --annotconf "$here/annotater.config" \
        --virusindex virus "$@" "$name.fastq" > "$name.log" 2>&1 \
        || { echo "FAIL: $name: pickaxe.pl exited with an error"; fail=1; }
    [[ -s $name.fastq.pickaxe/pickaxe.job ]] || { echo "FAIL: $name: no job file"; fail=1; return; }
    local got
    got=$(grep -E '^#SBATCH --(constraint|prefer)=' "$name.fastq.pickaxe/pickaxe.job" | cut -d ' ' -f 2 | paste -s -d ' ')
    [[ "$got" == "$expected" ]] || { echo "FAIL: $name: expected '$expected', got '$got'"; fail=1; }
}

check default "--constraint=amd --prefer=turin"
check genoa "--constraint=genoa" --constraint genoa
check none "" --constraint ''
NO_TURIN=1 check noturin "--constraint=amd"
SBATCH_CONSTRAINT=genoa check envconstraint "--constraint=amd"

if [[ $fail == 1 ]]; then
    echo "Test files and logs: $tmp"
    exit 1
fi
rm -rf "$tmp"
echo "PASS"
