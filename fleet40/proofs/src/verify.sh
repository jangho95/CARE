#!/bin/bash
set -euo pipefail
src=$(realpath "$(dirname "$0")")
data=$(realpath "$1")
out=$(realpath -m "$2")
mkdir -p "$out"
gcc -O2 "$src/drat-trim.c" -o "$out/drat-trim"
for n in random_41001 random_41009; do
    "$out/drat-trim" "$data/$n.cnf" "$data/$n.drat" > "$out/$n.log"
    tr '\r' '\n' < "$out/$n.log" | grep -x 's VERIFIED'
done
