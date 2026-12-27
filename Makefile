.PHONY: check check-c99 replay-c99 check-arb check-sabotage check-sympy figures pdf lean verify-sums

PAPER_PDF = full-nonradial-linear-stability-of-the-b-1-skyrmion-hedgehog-at-physical-and-zero-pion-mass.pdf
INTRO_PDF = intro/can-a-knotted-pion-wobble-without-unravelling.pdf
BUILD_DIR = $(CURDIR)/build_c99
ARB_BUILD_DIR = $(CURDIR)/build_arb

check: check-sympy check-c99 check-arb check-sabotage verify-sums

check-sympy:
	cd code && python3 identities.py && python3 identities2.py

replay-c99:
	sh code/replay.sh "$(BUILD_DIR)"

check-c99: replay-c99

check-arb:
	mkdir -p "$(ARB_BUILD_DIR)"
	cd code && python3 certify_arb.py --witness witness_data.json --out "$(ARB_BUILD_DIR)/arb_cert_results.json"
	python3 -c 'import json, sys; a=json.load(open("results/arb_cert_results.json")); b=json.load(open(sys.argv[1])); [d.pop("elapsed_sec", None) for x in (a,b) for d in x.values()]; assert a==b, "Arb deterministic fields mismatch"; print("ARB_PARITY_OK: all deterministic fields match results/arb_cert_results.json")' "$(ARB_BUILD_DIR)/arb_cert_results.json"

check-sabotage: replay-c99
	cd code && python3 sabotage.py --c99-bin "$(BUILD_DIR)/skyrmion_cert_O2"

verify-sums:
	sha256sum -c results/SHA256SUMS

figures:
	python3 code/generate_figures.py

pdf:
	mdtexpdf convert --read-metadata paper.md $(PAPER_PDF)
	cd intro && mdtexpdf convert --read-metadata intro.md ../$(INTRO_PDF)

lean:
	cd lean && lake build && lake env leanchecker SkyrmionStability
