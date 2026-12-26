#!/usr/bin/env bash
# Export the library before the change and build the program for both targets into `bin/`.
set -euo pipefail
cd "$(dirname "$0")"
out=$1
mkdir -p "$out" target
rm -rf target/before
mkdir target/before
git -C ../.. archive 9882298 src Cargo.toml README.md | tar -x -C target/before
sed 's/^name = "bitloom"/name = "bitloom-before"/' target/before/Cargo.toml > target/before/Cargo.new
mv target/before/Cargo.new target/before/Cargo.toml
cargo build --release --locked --target-dir target/default
cp target/default/release/postings-bench "$out/default"
if [ "$(uname -m)" = x86_64 ]; then
  RUSTFLAGS='-C target-cpu=x86-64-v3' cargo build --release --locked --target-dir target/v3
  cp target/v3/release/postings-bench "$out/v3"
fi
