#!/usr/bin/env bash
# Build at -O0 and -O2, run both, compare byte for byte, audit the binaries.
set -euo pipefail
cd "$(dirname "$0")"
OUT=../results; mkdir -p "$OUT"
FLAGS="-std=c99 -Wall -Wextra -Werror -ffp-contract=off -frounding-math -fno-fast-math -mno-fma -fno-builtin"
for o in 0 2; do gcc $FLAGS -O$o -o cert_O$o cert_shell_maximality.c; done
./cert_O0 > "$OUT/cert_O0.txt" & p0=$!
./cert_O2 > "$OUT/cert_O2.txt" & p2=$!
wait $p0; wait $p2
cmp "$OUT/cert_O0.txt" "$OUT/cert_O2.txt"
tail -n 1 "$OUT/cert_O2.txt" | grep -qx 'ALL CHECKS PASSED'
{
  gcc --version | head -n 1
  echo "flags: $FLAGS"
  echo "cert_O0.txt and cert_O2.txt: byte-identical"
  for o in 0 2; do
    echo "== cert_O$o"
    ldd cert_O$o | sed 's/ (0x[0-9a-f]*)//'
    objdump -d --no-show-raw-insn cert_O$o > dis_O$o.txt
    c() { grep -cE "$1" dis_O$o.txt || true; }
    echo "fused multiply-add instructions: $(c '\bvf(n?m)(add|sub)')"
    echo "hardware square roots: $(c '\b(v?sqrt[sp][sd]|fsqrt)\b')"
    echo "x87 transcendentals: $(c '\b(fsin|fcos|fsincos|fptan|fpatan|fyl2x|fyl2xp1|f2xm1)\b')"
    echo "any scalar or packed SSE/AVX floating arithmetic: $(c '\bv?(add|sub|mul|div|min|max)[sp][sd]\b')"
    echo "any x87 instruction: $(c '\sf(ld|st|add|sub|mul|div|ild|ist)[a-z]*\b')"
    echo "undefined symbols: $(nm -D --undefined-only cert_O$o | awk '{print $2}' | sort | tr '\n' ' ')"
    rm -f dis_O$o.txt
  done
} > "$OUT/binary_audit.txt"
# Build record: written only when the outputs agree (cmp above) and neither binary has a fused operation.
test "$(grep -c '^fused multiply-add instructions: 0$' "$OUT/binary_audit.txt")" = 2
{
  echo "-O0 == -O2: outputs byte-identical"
  echo "SHA-256 of both outputs: $(sha256sum "$OUT/cert_O2.txt" | cut -d' ' -f1)"
  echo "FMA=0 in both binaries (-ffp-contract=off -mno-fma)"
} > build_record.txt
sha256sum cert_shell_maximality.c run_cert.sh build_record.txt cert_O0 cert_O2 ../results/cert_O0.txt ../results/cert_O2.txt ../results/binary_audit.txt > "$OUT/SHA256SUMS"
cat "$OUT/binary_audit.txt" "$OUT/SHA256SUMS"
