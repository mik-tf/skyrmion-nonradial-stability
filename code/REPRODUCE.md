# Reproduction Guide

All commands below are intended to be run from the repository root directory.

1. **Symbolic algebraic identities (SymPy):**
   `cd code && python3 identities.py && python3 identities2.py`
2. **Standalone zero-libm C99 verifier (x86-64 SSE2, GCC/Clang):**
   `sh code/replay.sh "$(pwd)/build_c99"`
   (or `sh code/replay.sh build_c99`, which resolves `build_c99` to an absolute path before entering `code/`).
   Compiled with `-std=c99 -pedantic-errors -Wall -Wextra -Werror -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin`.
   Verified record (`results/c99_replay_record.txt`, `results/c99_ubsan_record.txt`): `-O0` and `-O2` pass positive-controlled disassembly and linkage audits (`fma=0`, `hwsqrt=0`, `x87=0`, `libm=0`) and `MXCSR_OK: 0x5f80`; the UBSan build (`-O1 -fsanitize=undefined -fno-sanitize-recover=all`) emits empty stderr and byte-identical stdout matching `-O0` and `-O2` (SHA-256 `ae8195e29b0432c2c8ca5fcbd6e6fd0222ce31879148ad84cc4e3f438a6bcb4e`).
3. **400-bit Arb ball-arithmetic verifier (`python-flint`):**
   `mkdir -p build_arb && (cd code && python3 certify_arb.py --witness witness_data.json --out ../build_arb/arb_cert_results.json)`
   Writing fresh output to `build_arb/arb_cert_results.json` preserves `results/arb_cert_results.json` and `results/SHA256SUMS` (since `elapsed_sec` varies per run); `make check-arb` compares all deterministic fields against `results/arb_cert_results.json`.
4. **Unsabotaged C99 positive controls (2/2) and sabotage suite (27/27):**
   `cd code && python3 sabotage.py --c99-bin ../build_c99/skyrmion_cert_O2`
   (`make check-sabotage` builds `build_c99/skyrmion_cert_O2` automatically if absent.)
5. **Lean 4.36.0 algebraic formalization:**
   `cd lean && lake build && lake env leanchecker SkyrmionStability`
6. **Figures and archived checksums:**
   `python3 code/generate_figures.py && sha256sum -c results/SHA256SUMS`
