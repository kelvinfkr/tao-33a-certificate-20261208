# An improved lower bound for the Ihara constant over F₂

Kairui Feng (SII & Tongji)

We obtain `A(2) ≥ 1572864/4949243 > 0.31779890379`. This improves the exact value `65536/206231` obtained from the conductor in Ma, Xing and Xing's Theorem 6.1 by `19726336/1020687333133`. The argument uses their genus-334 base field and their infinitude criterion for class field towers. [Ma, Xing and Xing, v2](https://arxiv.org/abs/2610.33649v2)

## The degree-13 place

Let `F = F₂[u]/(u^13 + u^4 + u^3 + u + 1)`. Encode each polynomial of degree at most 12 by the integer whose binary digits are its coefficients, starting at the constant term. In this encoding `x = 22` and `y = 7346` satisfy

```text
y² + (x³ + x + 1)y + x² + x = 0.
```

The modulus is irreducible by the prime-degree Frobenius test. Since `x` lies outside `F₂`, it generates `F` over `F₂`. The `y`-derivative is nonzero since a degree-three polynomial over `F₂` cannot vanish at `x`. The point thus defines a degree-13 place of the function field `H` in Theorem 6.1.

The coefficient `C = (x⁴ + x³ + x² + x)y + x² + x + 1` equals `5475` in the same encoding. For the five basis values `h = 1, x, x², x³, y`, respective roots of `z² + Cz = (x² + x)h` are `7762, 5527, 6159, 7970, 6984`. Since `C` is a unit, the roots are simple and lift at the place. Each basis extension splits there. For arbitrary `h` in the span, summing the indicated roots gives a root because the equation is additive over `F₂`. The place therefore splits in the compositum `k`. We need only one of the resulting degree-13 places of `k`.

## The conductor and tower

Use the 192 rational places of `k` as the splitting set. At depth two take two places of degree 6, one of degree 7, sixteen of degree 8, ten of degree 10, one of degree 12 and one of degree 13. Theorem 6.1 supplies all places of degrees at most 12 used here. The new place supplies degree 13.

The local rank parameter `n_p` in Theorem 1.1 equals the degree of the place for this choice of depth. Its sum is 272, so the generator lower bound is `81`. Over `F₂` the two quadratic terms combine to `1637τ²`. At `τ = 81/3274` their polynomial is `1 − 81τ + 1637τ² = −13/6548`. The strict inequality yields an infinite tower.

In the conductor bound from Corollary 5.5 and Riemann–Hurwitz, a depth-two place of degree `d` contributes at most `d(1 − 2^(-d))` to the normalized genus denominator. Summing these contributions, adding `334 − 1` and dividing the splitting count by this denominator yields `1572864/4949243`.

Run `python3 verify.py candidate.json`, followed by `python3 -m unittest -v`. The verifier checks the degree-13 place, the five roots, the strict tower inequality and the rational bound. The base-field genus and inventory of lower-degree places come from Theorem 6.1. The passage to an infinite tower uses Theorem 1.1 and Corollary 5.5 from the same preprint.

OpenAI Codex assisted with searching for the split place and conductor, implementing and independently checking the certificate, and drafting the exposition.

Run `python3 independent.py candidate.json` for the independent replay. It also recomputes the base-field ramification, genus and low-degree inventory, and rejects both a changed root and deletion of the degree-13 place.
