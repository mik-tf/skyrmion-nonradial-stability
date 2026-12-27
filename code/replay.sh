#!/bin/sh
# Standalone zero-libm C99 replay, strict ISO C99 pedantic check, disassembly
# audit (with positive control), UBSan verification, -O0 == -O2 == UBSan
# byte-identity check, and tool/hash archival.
# Usage: sh replay.sh <build_dir>
set -eu
D="${1:?build directory}"
mkdir -p "$D"
D="$(cd "$D" && pwd)"
cd "$(dirname "$0")"

# 1. Fail immediately if any required audit tool is missing
for tool in gcc objdump ldd sha256sum grep uname; do
  command -v "$tool" >/dev/null 2>&1 || { echo "FAIL: missing required tool '$tool'" >&2; exit 1; }
done

# 2. Portable POSIX disassembly regexes + positive control (no Bash $'...' quoting)
FMA_RE=':[[:space:]]+vfn?m(add|sub)'
HWSQRT_RE=':[[:space:]]+v?sqrt[sp][sd]'
X87_RE=':[[:space:]]+f(ld|st|add|mul|sub|div|ild|ist|sqrt|xch)([[:space:]]|[a-z0-9]*[[:space:]]|$)'

printf '  401000:\tvfmadd213sd %%xmm0,%%xmm1,%%xmm2\n' | grep -qE "$FMA_RE" || { echo "FAIL: FMA_RE positive control failed" >&2; exit 1; }
printf '  401004:\tsqrtsd %%xmm0,%%xmm1\n' | grep -qE "$HWSQRT_RE" || { echo "FAIL: HWSQRT_RE positive control failed" >&2; exit 1; }
printf '  401008:\tfldl   (%%rax)\n' | grep -qE "$X87_RE" || { echo "FAIL: X87_RE positive control failed (tab-prefixed fldl)" >&2; exit 1; }
printf '  40100c:   fstp   %%st(0)\n' | grep -qE "$X87_RE" || { echo "FAIL: X87_RE positive control failed (space-prefixed fstp)" >&2; exit 1; }
echo "AUDIT_REGEX_POSITIVE_CONTROL: PASS"

# 3. Record tool versions and source hashes
echo "HOST_PLATFORM: $(uname -s) $(uname -r) $(uname -m)"
echo "GCC_VERSION: $(gcc --version | head -n 1)"
echo "OBJDUMP_VERSION: $(objdump --version | head -n 1)"
echo "LDD_VERSION: $(ldd --version | head -n 1)"
echo "SOURCE_SHA256:"
sha256sum skyrmion_cert.c iv.h witness_data.h

# 4. Strict ISO C99 pedantic compile + disassembly + ldd audit (-O2 and -O0)
count_grep_re() {
  set +e
  _cnt=$(grep -cE "$1" "$2")
  _rc=$?
  set -e
  if [ "$_rc" -gt 1 ]; then
    echo "FAIL: grep error (rc=$_rc) checking $2" >&2
    exit 1
  fi
  printf '%s\n' "$_cnt"
}

F="-std=c99 -pedantic-errors -Wall -Wextra -Werror -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin"
for O in 2 0; do
  bin="$D/skyrmion_cert_O$O"
  dis="$D/dis_O$O.txt"
  lddf="$D/ldd_O$O.txt"
  gcc $F -O$O -o "$bin" skyrmion_cert.c
  objdump -d --no-show-raw-insn "$bin" > "$dis"
  ldd "$bin" > "$lddf"
  fma=$(count_grep_re "$FMA_RE" "$dis")
  hwsqrt=$(count_grep_re "$HWSQRT_RE" "$dis")
  x87=$(count_grep_re "$X87_RE" "$dis")
  libm=$(count_grep_re 'libm' "$lddf")
  echo "skyrmion_cert O$O: fma=$fma hwsqrt=$hwsqrt x87=$x87 libm=$libm"
  [ "$fma" = "0" ] || { echo "FAIL: FMA instruction found in O$O" >&2; exit 1; }
  [ "$hwsqrt" = "0" ] || { echo "FAIL: hwsqrt instruction found in O$O" >&2; exit 1; }
  [ "$x87" = "0" ] || { echo "FAIL: x87 instruction found in O$O" >&2; exit 1; }
  [ "$libm" = "0" ] || { echo "FAIL: linked against libm in O$O" >&2; exit 1; }
done

# 5. Build UBSan binary (-O1 -fsanitize=undefined -fno-sanitize-recover=all)
gcc $F -O1 -fsanitize=undefined -fno-sanitize-recover=all -o "$D/skyrmion_cert_ubsan" skyrmion_cert.c

echo "ARTIFACT_SHA256:"
(cd "$D" && sha256sum skyrmion_cert_O2 skyrmion_cert_O0 skyrmion_cert_ubsan dis_O2.txt dis_O0.txt)

# 6. Execute -O2, -O0, and UBSan; check byte-identical stdout and zero UBSan stderr
"$D/skyrmion_cert_O2" > "$D/c99_O2.txt" 2> "$D/c99_O2.err"
[ ! -s "$D/c99_O2.err" ] || { echo "FAIL: unexpected stderr from O2:" >&2; cat "$D/c99_O2.err" >&2; exit 1; }

"$D/skyrmion_cert_O0" > "$D/c99_O0.txt" 2> "$D/c99_O0.err"
[ ! -s "$D/c99_O0.err" ] || { echo "FAIL: unexpected stderr from O0:" >&2; cat "$D/c99_O0.err" >&2; exit 1; }

"$D/skyrmion_cert_ubsan" > "$D/c99_ubsan.txt" 2> "$D/c99_ubsan.err"
[ ! -s "$D/c99_ubsan.err" ] || { echo "FAIL: UBSan emitted diagnostics:" >&2; cat "$D/c99_ubsan.err" >&2; exit 1; }

h2=$(sha256sum < "$D/c99_O2.txt" | cut -c1-64)
h0=$(sha256sum < "$D/c99_O0.txt" | cut -c1-64)
hu=$(sha256sum < "$D/c99_ubsan.txt" | cut -c1-64)
[ "$h2" = "$h0" ] || { echo "FAIL: -O0 and -O2 outputs differ" >&2; diff -u "$D/c99_O0.txt" "$D/c99_O2.txt" >&2; exit 1; }
[ "$h2" = "$hu" ] || { echo "FAIL: -O2 and UBSan outputs differ" >&2; diff -u "$D/c99_O2.txt" "$D/c99_ubsan.txt" >&2; exit 1; }

echo "PARITY_OK: -O0 == -O2 == UBSan byte-identical, SHA-256 $h2"
cat "$D/c99_O2.txt"
