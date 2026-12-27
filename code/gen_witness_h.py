"""Export witness_data.json into an exact dyadic-rational C99 header witness_data.h
(every knot r_j, value z_j, and derivative d_j is an exact dyadic rational with
denominator dividing 2^16, hence bit-exact as an IEEE 754 binary64 double).
"""
import json
from fractions import Fraction


def assert_dyadic(num, den):
    assert den > 0 and (den & (den - 1)) == 0, f"Not dyadic: {num}/{den}"
    # Check exact representability in IEEE 754 binary64
    f = float(Fraction(num, den))
    assert Fraction(f) == Fraction(num, den), f"Not binary64 exact: {num}/{den}"
    return f


def fmt_case(prefix, w):
    knots = w["knots"]
    z_vals = w["z_vals"]
    d_vals = w["d_vals"]
    n_knots = len(knots)
    assert len(z_vals) == n_knots and len(d_vals) == n_knots

    ab = w["arb_bracket"]
    cb = w["c99_bracket"]
    arb_lo = Fraction(int(ab["lo_num"]), 1 << int(ab["shift"]))
    arb_hi = Fraction(int(ab["hi_num"]), 1 << int(ab["shift"]))
    c99_lo = Fraction(int(cb["lo_num"]), 1 << int(cb["shift"]))
    c99_hi = Fraction(int(cb["hi_num"]), 1 << int(cb["shift"]))
    assert c99_lo < arb_lo < arb_hi < c99_hi, f"{prefix}: bracket ordering violated"

    c99_shift = int(cb["shift"])
    c99_den = 1 << c99_shift
    assert_dyadic(int(cb["lo_num"]), c99_den)
    assert_dyadic(int(cb["hi_num"]), c99_den)

    lines = []
    lines.append(f"#define {prefix}_NKNOTS {n_knots}")
    lines.append(f"#define {prefix}_RTAIL {w['r_tail'][0]}.0")
    # Binary64 exact shooting bracket from canonical c99_bracket in witness_data.json
    lines.append(f"static const double {prefix}_B_LO = {int(cb['lo_num'])}.0 / {c99_den}.0;")
    lines.append(f"static const double {prefix}_B_HI = {int(cb['hi_num'])}.0 / {c99_den}.0;")
    lines.append(f"static const double {prefix}_Z_LEFT = {assert_dyadic(*w['z_left']):.17g};")
    lines.append(f"static const double {prefix}_Z_RIGHT = {assert_dyadic(*w['z_right']):.17g};")

    def arr_dbl(name, pairs):
        vals = [f"{assert_dyadic(n, d):.17g}" for n, d in pairs]
        return f"static const double {prefix}_{name}[{len(vals)}] = {{\n  " + ",\n  ".join(vals) + "\n};"

    lines.append(arr_dbl("KNOTS", knots))
    lines.append(arr_dbl("ZVALS", z_vals))
    lines.append(arr_dbl("DVALS", d_vals))
    return "\n".join(lines) + "\n"


def main():
    wdata = json.load(open("witness_data.json"))
    out = [
        "/* Auto-generated from witness_data.json by gen_witness_h.py.",
        "   Every knot, z-value, derivative, and bracket endpoint is a bit-exact binary64 dyadic",
        "   loaded from the single shared bracket definition in witness_data.json.",
        "   Treated strictly as untrusted hints by skyrmion_cert.c. */",
        "#ifndef WITNESS_DATA_H",
        "#define WITNESS_DATA_H",
        "",
    ]
    for name, prefix in [("massive", "MS"), ("massless", "ML")]:
        out.append(fmt_case(prefix, wdata[name]))
    out.append("#endif /* WITNESS_DATA_H */\n")
    with open("witness_data.h", "w") as f:
        f.write("\n".join(out))
    print("Wrote witness_data.h")


if __name__ == "__main__":
    main()
