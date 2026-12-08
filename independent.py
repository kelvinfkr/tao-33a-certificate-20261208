"""Exact replay of the 33a audit. Uses only the Python standard library."""

import argparse
from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction
from hashlib import sha256
import json
from math import comb
from pathlib import Path


PIN = '6d91f9bb538aa46592df4eaf640119274917bf7ec0cdba5259531173b48feaea'
A, C, D, E = 0b1011, 0b110, 0b11110, 0b111
P7 = 0b10001001
CANDIDATE_COUNTS = {6: 2, 7: 1, 8: 16, 10: 10, 12: 1, 13: 1}
PRIOR_COUNTS = {6: 2, 8: 16, 10: 12, 12: 1}


def require(condition, explanation):
    if not condition:
        raise ValueError(explanation)


def degree(polynomial):
    return polynomial.bit_length() - 1


def product(left, right):
    result = 0
    while right:
        low_bit = right & -right
        result ^= left << degree(low_bit)
        right ^= low_bit
    return result


def remainder(numerator, denominator):
    while degree(numerator) >= degree(denominator):
        numerator ^= denominator << (degree(numerator) - degree(denominator))
    return numerator


def gcd(left, right):
    while right:
        left, right = right, remainder(left, right)
    return left


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def rabin(modulus):
    n = degree(modulus)
    if n < 1:
        return False, 0, {}
    x = remainder(2, modulus)
    powers = [x]
    for _ in range(n):
        powers.append(remainder(product(powers[-1], powers[-1]), modulus))
    prime_divisors = [p for p in divisors(n)[1:] if len(divisors(p)) == 2]
    gcds = {p: gcd(powers[n // p] ^ x, modulus) for p in prime_divisors}
    return powers[n] == x and all(g == 1 for g in gcds.values()), powers[n], gcds


class Field:
    def __init__(self, modulus):
        require(rabin(modulus)[0], f'reducible modulus {modulus}')
        self.modulus = modulus
        self.degree = degree(modulus)
        self.size = 1 << self.degree

    def mul(self, a, b):
        return remainder(product(a, b), self.modulus)

    def square(self, a):
        return self.mul(a, a)

    def power(self, a, n):
        value = 1
        while n:
            if n & 1:
                value = self.mul(value, a)
            a = self.square(a)
            n >>= 1
        return value

    def inv(self, a):
        require(a != 0, 'division by zero')
        return self.power(a, self.size - 2)

    def sqrt(self, a):
        for _ in range(self.degree - 1):
            a = self.square(a)
        return a

    def trace(self, a):
        out = 0
        for _ in range(self.degree):
            out ^= a
            a = self.square(a)
        require(out in (0, 1), 'trace is outside F2')
        return out

    def eval(self, polynomial, x):
        value = 0
        for i in range(degree(polynomial), -1, -1):
            value = self.mul(value, x) ^ ((polynomial >> i) & 1)
        return value


def basis(field, x, y):
    return (1, x, field.square(x), field.mul(field.square(x), x), y)


def b_value(field, x, y):
    return field.mul(field.eval(D, x), y) ^ field.eval(E, x)


def f_value(field, x, y):
    return field.square(y) ^ field.mul(field.eval(A, x), y) ^ field.eval(C, x)


def witness(field, x, y, zs, emit=True):
    require(len(zs) == 5 and all(type(a) is int and 0 <= a < field.size for a in [x, y, *zs]),
            'expected seven canonical residue representatives')
    a, b, c = field.eval(A, x), b_value(field, x, y), field.eval(C, x)
    require(f_value(field, x, y) == 0 and a and b, 'invalid base point or nonunit derivative')
    orbit = [x]
    while field.square(orbit[-1]) != x:
        orbit.append(field.square(orbit[-1]))
    require(len(orbit) == field.degree == 13, 'incorrect Frobenius orbit degree')
    h_values = basis(field, x, y)
    left = [field.square(z) ^ field.mul(b, z) for z in zs]
    right = [field.mul(c, h) for h in h_values]
    require(left == right, f'original z equations give {left} != {right}')
    b_inverse = field.inv(b)
    ws = [field.mul(z, b_inverse) for z in zs]
    normalized = [field.mul(r, field.square(b_inverse)) for r in right]
    require([field.square(w) ^ w for w in ws] == normalized, 'normalization mismatch')
    traces = [field.trace(r) for r in normalized]
    require(traces == [0] * 5, 'non-split residue factors')
    if emit:
        print(f'13-point: A={a}, B={b}, C={c}, Frobenius x orbit={orbit}')
        print(f'13-point: h={h_values}, original left=right={right}, normalized w={ws}, rhs={normalized}, traces={traces}')
        print('13-point: 32 distinct residue tuples over a base point of exact degree 13')
    return 1 << len(zs)


def series_add(a, b):
    return tuple(x ^ y for x, y in zip(a, b))


def series_mul(field, a, b):
    result = [0, 0, 0]
    for i in range(3):
        for j in range(3 - i):
            result[i + j] ^= field.mul(a[i], b[j])
    return tuple(result)


def series_eval(field, polynomial, x):
    value = (0, 0, 0)
    for i in range(degree(polynomial), -1, -1):
        value = series_mul(field, value, x)
        value = series_add(value, ((polynomial >> i) & 1, 0, 0))
    return value


def reduced_coefficients(field, numerator, denominator):
    """Return t^-1 and t^0 after cancelling the sole possible even pole t^-2."""
    _, b1, b2 = denominator
    require(denominator[0] == 0 and b1 != 0, 'expected a simple zero of the denominator factor')
    inverse = field.inv(field.square(b1))
    minus_two = field.mul(numerator[0], inverse)
    minus_one = field.mul(numerator[1], inverse) ^ field.sqrt(minus_two)
    constant = field.mul(numerator[2] ^ field.mul(minus_two, field.square(b2)), inverse)
    return minus_one, constant


def local_character_table(modulus, parameter_is_y):
    field = Field(modulus)
    a = 2
    if parameter_is_y:
        b = field.square(a)
        # F_x = (x^2+1)y+1. Use t=y-b and solve for x.
        derivative = field.mul(field.square(a) ^ 1, b) ^ 1
    else:
        b = field.power(a, 5) ^ field.square(a)
        # F_y = A. Use t=x-a and solve for y.
        derivative = field.eval(A, a)
    require(f_value(field, a, b) == 0 and b_value(field, a, b) == 0 and derivative != 0,
            'exceptional point data failed')
    x, y = (a, 0, 0), (b, 0, 0)

    def equation(x_series, y_series):
        lhs = series_mul(field, y_series, y_series)
        lhs = series_add(lhs, series_mul(field, series_eval(field, A, x_series), y_series))
        return series_add(lhs, series_eval(field, C, x_series))

    def lift(fixed, coordinate, solve_x):
        coordinate = list(coordinate)
        for order in (1, 2):
            residual = equation(coordinate, fixed) if solve_x else equation(fixed, coordinate)
            coordinate[order] = field.mul(residual[order], field.inv(derivative))
        return tuple(coordinate)

    if parameter_is_y:
        y = (b, 1, 0)
        x = lift(y, x, True)
    else:
        x = (a, 1, 0)
        y = lift(x, y, False)
    require(equation(x, y) == (0, 0, 0), 'Hensel coefficients failed')
    denominator = series_add(series_mul(field, series_eval(field, D, x), y), series_eval(field, E, x))
    x_squared = series_mul(field, x, x)
    h_basis = [(1, 0, 0), x, x_squared, series_mul(field, x_squared, x), y]
    numerators = [series_mul(field, series_eval(field, C, x), h) for h in h_basis]
    rows = {}
    for mask in range(1, 32):
        numerator = (0, 0, 0)
        for i in range(5):
            if (mask >> i) & 1:
                numerator = series_add(numerator, numerators[i])
        pole, constant = reduced_coefficients(field, numerator, denominator)
        rows[mask] = (pole, field.trace(constant))
    print(f'P{field.degree}: x(t)={x}, y(t)={y}, B(t)={denominator}')
    print(f'P{field.degree}: reduced t^-1 coefficients by masks 1..31 = {[p for p, _ in rows.values()]}')
    print(f'P{field.degree}: unramified masks with residue traces = {[(m, r) for m, (p, r) in rows.items() if not p]}')
    return rows


def base_geometry():
    require(product(E, E) ^ product(product(E, D), A) ^ product(product(D, D), C) == product(A, P7),
            'unexpected norm of B')
    f3 = Field(A)
    tangent = (2, 1, 0)
    pole, _ = reduced_coefficients(f3, series_eval(f3, C, tangent), series_eval(f3, A, tangent))
    require(pole != 0, 'H/F2(x) should ramify at the cubic')
    genus_h = (2 - 4 + 2 * degree(A)) // 2
    print(f'H/F2(x): norm(B)=({A})*({P7}), reduced pole coefficient of C/A^2 at cubic={pole}, genus={genus_h}')
    p3, p7 = local_character_table(A, True), local_character_table(P7, False)
    require(all(p for p, _ in p7.values()), 'P7 should ramify in every nonzero combination')
    # Each mask gives a nonzero global AS class because it has an odd reduced pole at P7.
    degree_k = len(p7) + 1
    char_degrees = Counter(2 * 3 * bool(p3[m][0]) + 2 * 7 * bool(p7[m][0]) for m in p7)
    delta = sum(deg * count for deg, count in char_degrees.items())
    genus_k = (2 + degree_k * (2 * genus_h - 2) + delta) // 2
    exceptional_k = Counter()
    for d, rows in [(3, p3), (7, p7)]:
        unramified = [trace for pole, trace in rows.values() if not pole]
        inertia = degree_k // (len(unramified) + 1)
        residue = 1 + any(unramified)
        count = degree_k // (inertia * residue)
        exceptional_k[d * residue] += count
        print(f'P{d} in k/H: e={inertia}, f={residue}, places={count}, degree={d * residue}')
    print(f'k/H: order={degree_k}, character conductor degrees={dict(sorted(char_degrees.items()))}, genus={genus_k}')
    return genus_k, exceptional_k


def open_split_counts(n):
    f = Field(next(m for m in range((1 << n) + 1, 1 << (n + 1), 2) if rabin(m)[0]))
    as_roots = {}
    for w in range(f.size):
        as_roots.setdefault(f.square(w) ^ w, []).append(w)
    splits = 0
    for x in range(f.size):
        a = f.eval(A, x)
        if a == 0:
            continue
        c = f.eval(C, x)
        rhs_h = f.mul(c, f.inv(f.square(a)))
        for w in as_roots.get(rhs_h, ()):
            y = f.mul(a, w)
            b = b_value(f, x, y)
            if b:
                ratio = f.mul(c, f.inv(f.square(b)))
                if all(f.mul(ratio, h) in as_roots for h in basis(f, x, y)):
                    splits += 1
    return f.modulus, splits


def inventory(exceptional):
    open_closed = {}
    for n in sorted({d for t in CANDIDATE_COUNTS if t != 13 for d in divisors(t)} | {1}):
        modulus, splits = open_split_counts(n)
        points = 32 * splits
        known = sum(d * open_closed[d] for d in divisors(n)[:-1])
        open_closed[n], residue = divmod(points - known, n)
        require(residue == 0 and open_closed[n] >= 0, 'invalid closed-point inversion')
        print(f'n={n:2d}: modulus={modulus:4d}, split affine H-points={splits:3d}, open k-points={points:4d}, open k-places={open_closed[n]}')
    # The two rational places at infinity split (valuation argument in verdict.md).
    open_closed[1] += 2 * 32
    return {d: count + exceptional[d] for d, count in open_closed.items()}


def unit_quotient_size(degree_of_place, exponent):
    layers = exponent - 1
    return 2 ** (degree_of_place * (layers - layers // 2))


def tower(counts, t, exponent_three_at_six=0):
    # Thm 1.1 for p=q=2; Cor. 5.5 for each local bound.
    rank_sum = sum(d * n for d, n in counts.items())
    rank_lower = 1 + rank_sum - t
    commutators = sum(n * comb(d, 2) for d, n in counts.items())
    coefficient = rank_lower + t - 1 + commutators + rank_sum
    tau = Fraction(rank_lower, 2 * coefficient)
    minimum = 1 - rank_lower * tau + coefficient * tau**2
    discriminant = rank_lower**2 - 4 * coefficient
    contributions = []
    for d, n in counts.items():
        for i in range(n):
            nu = 3 if d == 6 and i < exponent_three_at_six else 2
            numerator = 2 + sum(unit_quotient_size(d, j) for j in range(2, nu))
            contributions.append(d * (nu - Fraction(numerator, unit_quotient_size(d, nu))))
    conductor_upper = sum(contributions)
    return rank_sum, rank_lower, commutators, coefficient, discriminant, tau, minimum, conductor_upper


def decimal(value):
    with localcontext() as context:
        context.prec = 42
        return Decimal(value.numerator) / Decimal(value.denominator)


def run(path):
    raw = path.read_bytes()
    digest = sha256(raw).hexdigest()
    require(digest == PIN, f'unexpected candidate SHA256 {digest}')
    data = json.loads(raw)
    print(f'candidate SHA256 = {digest}')
    require(data['problem'] == '33a' and data['base'] == 'MXX2026 arXiv:2610.33649v2 Theorem 6.1',
            'wrong problem or paper version')
    data_field = data['field']
    modulus = data_field['modulus_bits']
    ok, frobenius, gcds = rabin(modulus)
    require(data_field['degree'] == degree(modulus) == 13 and ok, 'Rabin irreducibility failed')
    print(f'Rabin: modulus={modulus}, u^(2^13) mod modulus={frobenius}, gcd checks={gcds}')
    field = Field(modulus)
    x, y, zs = data_field['x'], data_field['y'], data_field['z']
    split_degree_13 = witness(field, x, y, zs)
    genus, exceptional = base_geometry()
    counts = inventory(exceptional)
    t = counts[1]
    counts[13] = split_degree_13  # Each Frobenius orbit meets the given fiber once.
    print(f'k inventory (lower bound at 13) = {counts}')
    require((genus, t) == (data['genus'], data['rational_places']) == (334, 192), 'wrong base geometry')
    requested = {int(d): n for d, n in data['conductor'].items()}
    require(data['conductor_exponents'] == 2 and requested == CANDIDATE_COUNTS and
            data['deg13_place'] == {'count_used': 1, 'residue_extension': 'split completely'},
            'unexpected candidate construction')
    require(all(counts[d] >= n for d, n in requested.items()), 'insufficient distinct conductor places')
    computed = {}
    for name, selected, depth_three in [('candidate', requested, 0), ('paper', PRIOR_COUNTS, 1),
                                         ('red-delete-13', {d: n for d, n in requested.items() if d != 13}, 0)]:
        rank_sum, d, comms, c, discr, tau, minimum, average_upper = tower(selected, t, depth_three)
        print(f'{name}: sum_n={rank_sum}, d={d}, commutators={comms}, coefficient={c}, discriminant={discr}, tau={tau}, polynomial={minimum}')
        if name.startswith('red-'):
            require(discr < 0 and minimum > 0 and c > 0, 'red control should fail the tower criterion')
            print(f'{name}: REJECTED, no negative value on (0,1)')
            continue
        require(0 < tau < 1 and d >= 1 and minimum < 0, 'tower criterion failed')
        denominator = genus - 1 + average_upper / 2
        bound = t / denominator
        computed[name] = bound
        print(f'{name}: mean conductor <= {average_upper}, denominator <= {denominator}, A(2) >= {bound} = {decimal(bound)}')
        if name == 'candidate':
            require((d, c, tau, minimum, bound) == (data['generator_lower'], data['quadratic_coefficient'],
                    Fraction(data['tau']), Fraction(data['negative_value']), Fraction(data['bound'])), 'candidate arithmetic mismatch')
    gain = computed['candidate'] - computed['paper']
    require(computed['paper'] == Fraction(data['prior']) and gain == Fraction(data['improvement']) > 0,
            'comparison mismatch')
    print(f'exact improvement = {gain} = {decimal(gain)}')
    try:
        witness(field, x, y, [zs[0] ^ 1, *zs[1:]], emit=False)
    except ValueError as exc:
        require(str(exc).startswith('original z equations'), 'wrong red control failure')
        print(f'red-z0-bit: REJECTED, {exc}')
    else:
        raise ValueError('red control unexpectedly accepted')
    print('PASS exact replay')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('candidate', nargs='?', type=Path, default=Path(__file__).resolve().parent.parent / 'candidate.json')
    run(parser.parse_args().candidate)
