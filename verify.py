"""Check the finite data for the Tao 33a degree-13-place construction."""

from argparse import ArgumentParser
from fractions import Fraction
import json
from math import comb
from pathlib import Path
import sys


def require(condition, message):
    if not condition:
        raise ValueError(message)


def mul(a, b, modulus):
    degree_bit = 1 << (modulus.bit_length() - 1)
    result = 0
    while b:
        if b & 1:
            result ^= a
        b >>= 1
        a <<= 1
        if a & degree_bit:
            a ^= modulus
    return result


def verify_place(field):
    degree, modulus, x, y, roots = (field[key] for key in ("degree", "modulus_bits", "x", "y", "z"))
    require(degree == 13 and type(modulus) is int and modulus.bit_length() == degree + 1,
            "expected a monic binary degree-13 polynomial")
    # For prime degree 13, Rabin's test requires T^(2^13)=T modulo the
    # polynomial and coprimality with T^2+T. The latter is f(0)=f(1)=1.
    require(modulus & 1 and bin(modulus).count("1") % 2 == 1, "linear factor")
    frobenius = 2
    for _ in range(degree):
        frobenius = mul(frobenius, frobenius, modulus)
    require(frobenius == 2, "polynomial is reducible")
    require(len(roots) == 5 and all(type(value) is int and 0 <= value < 1 << degree
                                  for value in (x, y, *roots)), "invalid field encoding")
    require(x not in (0, 1), "the point fails the exact-degree test")

    x2 = mul(x, x, modulus)
    x3 = mul(x2, x, modulus)
    x4 = mul(x2, x2, modulus)
    A = x3 ^ x ^ 1
    B = x2 ^ x
    require(A and mul(y, y, modulus) ^ mul(A, y, modulus) ^ B == 0,
            "H equation or affine smoothness failed")
    C = mul(x4 ^ x3 ^ x2 ^ x, y, modulus) ^ x2 ^ x ^ 1
    require(C != 0, "the Artin–Schreier specialization is ramified")
    for h, z in zip((1, x, x2, x3, y), roots):
        require(mul(z, z, modulus) ^ mul(C, z, modulus) == mul(B, h, modulus),
                "residue extension does not split for one generator")
    return len(roots), C


def ratio(genus, t, counts, tau):
    """Apply the p=2 depth-two specialization of MXX2026."""
    n = sum(degree * multiplicity for degree, multiplicity in counts.items())
    generator = 1 + n - t
    coefficient = 2 * n + sum(comb(degree, 2) * multiplicity for degree, multiplicity in counts.items())
    gs = 1 - generator * tau + coefficient * tau * tau
    require(generator >= 1 and 0 < tau < 1 and gs < 0, "tower inequality failed")
    cost = sum(degree * multiplicity * (1 - Fraction(1, 2**degree))
               for degree, multiplicity in counts.items())
    return Fraction(t, genus - 1 + cost), generator, coefficient, gs


def verify(certificate):
    roots, C = verify_place(certificate["field"])
    genus, t = certificate["genus"], certificate["rational_places"]
    require((genus, t) == (334, 192), "base field differs from MXX2026 Theorem 6.1")
    require(certificate["conductor_exponents"] == 2, "certificate requires depth two")
    counts = {int(key): value for key, value in certificate["conductor"].items()}
    # The first five counts are stated or implied by Theorem 6.1. One
    # additional degree-13 place is supplied by verify_place.
    inventory = {6: 2, 7: 1, 8: 16, 10: 12, 12: 1, 13: 1}
    require(all(degree in inventory and type(value) is int and 0 < value <= inventory[degree]
                for degree, value in counts.items()), "conductor asks for unsupported places")
    old, *_ = ratio(genus, t, {6: 2, 8: 16, 10: 12, 12: 1}, Fraction(81, 3256))
    new, lower, coefficient, gs = ratio(genus, t, counts, Fraction(certificate["tau"]))
    require((lower, coefficient, gs) ==
            (certificate["generator_lower"], certificate["quadratic_coefficient"],
             Fraction(certificate["negative_value"])), "tower data mismatch")
    require(new == Fraction(certificate["bound"]) and old == Fraction(certificate["prior"])
            and new > old and new - old == Fraction(certificate["improvement"]),
            "bound comparison failed")
    return {"roots": roots, "nonzero_derivative": C, "tower_value": str(gs),
            "bound": str(new), "previous_bound": str(old), "gain": str(new - old)}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("certificate", type=Path)
    args = parser.parse_args()
    try:
        print(json.dumps(verify(json.loads(args.certificate.read_text())), sort_keys=True))
    except (ValueError, TypeError, KeyError) as error:
        sys.exit(f"FAIL: {error}")
