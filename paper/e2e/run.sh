#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
clang++ -std=c++20 -O3 -mcpu=native main.cpp -o "$tmp/pgl"
head -n 5 batches.txt > "$tmp/test"
echo 'scheme,n,rep,phase,bytes,prover_ms,verifier_ms,setup_ms' > "$tmp/results.csv"
for mode in merged direct; do
   "$tmp/pgl" "$tmp/test" "$mode" test >/dev/null
   "$tmp/pgl" batches.txt "$mode" >> "$tmp/results.csv"
done
mv "$tmp/results.csv" results.csv
python3 report.py
python3 validate.py
