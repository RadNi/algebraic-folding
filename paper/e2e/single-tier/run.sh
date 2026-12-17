#!/bin/sh
set -eu
cd "$(dirname "$0")"
dir=$(mktemp -d)
trap 'rm -rf "$dir"' EXIT
python3 -B -c 'from report import batch_data; batch_data()'
tail -n 260 ../batches.txt > "$dir/batches"
for mode in fixed packed; do
  flags=''
  if [ "$mode" = fixed ]; then flags=-DFIXED_WIDTH; fi
  clang++ -std=c++20 -mcpu=native -O3 -Wall -Wextra $flags bench.cpp -o "$dir/bench"
  "$dir/bench" "$dir/batches" > "$dir/$mode.csv"
done
cp "$dir/fixed.csv" "$dir/packed.csv" .
python3 report.py
if [ "${1:-}" = test ]; then
    head -65 "$dir/batches" > "$dir/test"
    "$dir/bench" "$dir/test" test >/dev/null
fi
