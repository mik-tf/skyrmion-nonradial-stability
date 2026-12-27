"""Zero-trust sabotage test suite for both the standalone C99 verifier
(skyrmion_cert_O2) and the 400-bit Arb verifier (certify_arb.py).

Every sabotage mode MUST fail with its exact reason-specific exit code AND
expected diagnostic string (arbitrary crashes or wrong failure modes fail
the suite immediately).
"""
import argparse
import os
import subprocess
import sys

if not __debug__:
    sys.stderr.write("CERT_FAIL[17]: sabotage.py cannot run under -O/-OO\n")
    sys.exit(17)

# (mode, expected_rc, expected_diag_substr, description)
COMMON_MODES = [
    ("bad_bracket", 10, "shooting bracket failed", "shift shooting bracket off true profile (same-side exits)"),
    ("tail_corridor_too_small", 11, "tail", "shrink tail corridor delta by 1e-10 (breaks outward exit)"),
    ("k0_shift", 12, "K=0", "shift K=0 dilation quantity J down by 50"),
    ("k1_discontinuous", 13, "continuity", "break C0 continuity of K=1 witness at knot 1 (production check)"),
    ("k1_bad_z", 14, "K=1", "replace K=1 witness z(r) by invalid constant"),
    ("k2_L3", 15, "K>=2", "test K>=2 certificate at L=3 (below L_crit ~ 3.44)"),
]

MASSIVE_ONLY_MODES = [
    ("k0_jet_counterexample", 12, "K=0", "audit #2 ODE jet counterexample (old H+m^2M/(2T)>0, true J/T<0)"),
]


def run_cmd(cmd):
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    return p.returncode, (p.stdout + "\n" + p.stderr).strip()


def check_control(tag, cmd, exp_diag):
    rc, out = run_cmd(cmd)
    lines = [ln for ln in out.splitlines() if ln.strip()]
    last = lines[-1] if lines else "(no output)"
    assert rc == 0 and exp_diag in out, f"unsabotaged control failed [{tag}]: rc={rc} | {last}"
    print(f"PASS_CONTROL [{tag}] rc={rc} (expected 0) | {last}")
    return 0


def check_reject(tag, cmd, exp_rc, exp_diag, desc):
    rc, out = run_cmd(cmd)
    lines = [ln for ln in out.splitlines() if ln.strip()]
    last = lines[-1] if lines else "(no output)"
    ok = (rc != 0) and (rc == exp_rc) and (exp_diag in out)
    if ok:
        assert rc != 0
        print(f"PASS_REJECT [{tag}] rc={rc} (expected {exp_rc}) | {last}")
        return 0
    print(f"FAIL_CHECK  [{tag}] rc={rc} (expected {exp_rc}, diag='{exp_diag}') | {last} | ({desc})")
    return 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--c99-bin", default="./skyrmion_cert_O2")
    ap.add_argument("--replay-build", default=None)
    ap.add_argument("--skip-arb", action="store_true")
    args = ap.parse_args()

    if args.replay_build:
        code_dir = os.path.dirname(os.path.abspath(__file__))
        replay_sh = os.path.join(code_dir, "replay.sh")
        rp = subprocess.run(["sh", replay_sh, args.replay_build], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        if rp.returncode != 0 or "PARITY_OK:" not in rp.stdout or "ALL_C99_CERTIFICATES_PASSED" not in rp.stdout:
            sys.stderr.write(f"C99 replay failed (rc={rp.returncode}):\n{rp.stdout}\n{rp.stderr}\n")
            sys.exit(1)
        args.c99_bin = os.path.join(args.replay_build, "skyrmion_cert_O2")

    failures = 0
    total = 0

    print("=== UNSABOTAGED POSITIVE CONTROLS (C99) ===")
    for case in ("massive", "massless"):
        check_control(
            f"C99 {case:8s} unsabotaged_control     ",
            [args.c99_bin, case],
            f"CASE {case} CERTIFIED",
        )

    print("\n=== C99 SABOTAGE SUITE ===")
    for case in ("massive", "massless"):
        modes = list(COMMON_MODES) + (MASSIVE_ONLY_MODES if case == "massive" else [])
        for mode, exp_rc, exp_diag, desc in modes:
            total += 1
            failures += check_reject(
                f"C99 {case:8s} {mode:24s}",
                [args.c99_bin, case, "--sabotage", mode],
                exp_rc,
                exp_diag,
                desc,
            )

    if not args.skip_arb:
        print("\n=== ARB SABOTAGE SUITE ===")
        for case in ("massive", "massless"):
            modes = list(COMMON_MODES) + (MASSIVE_ONLY_MODES if case == "massive" else [])
            for mode, exp_rc, exp_diag, desc in modes:
                total += 1
                failures += check_reject(
                    f"Arb {case:8s} {mode:24s}",
                    [sys.executable, "certify_arb.py", "--case", case, "--sabotage", mode],
                    exp_rc,
                    exp_diag,
                    desc,
                )
        # Reject python -O optimized execution (which strips asserts)
        total += 1
        failures += check_reject(
            "Arb opt-O    python_O_forbidden      ",
            [sys.executable, "-O", "certify_arb.py", "--case", "massive"],
            17,
            "optimized execution",
            "reject python3 -O execution",
        )

    print(f"\nSABOTAGE_SUMMARY: {total - failures}/{total} sabotages rejected with exact code & diagnostic (failures={failures})")
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
