# Powerful numbers flanked by six squarefree neighbors

[Original question / 原题](https://oeis.org/A401306)

Private proof note for Amiram Eldar, 2 December 2026.

The empirical relative density recorded in [A401306](https://oeis.org/A401306) exists. The following formula determines it; in particular its decimal expansion begins 0.2268.

Let J={−3,−2,−1,1,2,3}. For squarefree b and a prime p, let r_p(b) be the number of residues u modulo p² for which p² divides b³u²+h for at least one h in J. Then the density relative to the powerful integers is

    C = (zeta(3)/zeta(3/2)) sum_{b squarefree} b^(−3/2) product_p (1−r_p(b)/p²).

**Proof.** Every positive powerful integer has a unique expression b³u² with b squarefree: a prime goes into b exactly when its exponent is odd. For fixed b, avoidance of the forbidden square divisors at primes through P gives, by the Chinese remainder theorem, the finite product of the local densities. For larger primes, take P>max(3,b). Each of the six quadratics has at most two roots modulo p²: any root is a simple nonzero root modulo p and lifts uniquely. For 1≤u≤Y, a prime square dividing a nonzero b³u²+h has p≤O_b(Y). The number of u excluded by some p>P is thus bounded above by

    12 Y sum_{p>P} 1/p² + 12 pi(O_b(Y)) + O_b(1).

The possible zeros of the quadratics affect only finitely many u. The second term is o_b(Y). Letting Y tend to infinity and then P to infinity proves the infinite product for this b. All local densities are positive, as seen explicitly below.

Up to X, each b contributes at most sqrt(X)b^(−3/2) values of u. The convergent tail in b permits summing the individual asymptotics after division by sqrt(X). Without the neighbor conditions the limiting constant is the sum of b^(−3/2) over squarefree b, or zeta(3/2)/zeta(3). Taking their ratio proves the formula.

**Local factors.** At 2 a powerful integer must be divisible by four for all six neighbors to survive. The factor is 1 for even b and 1/2 for odd b. At any odd p dividing b there are no excluded residues. For p=3 not dividing b there are four excluded residues. For p≥5 not dividing b the six target values are distinct modulo p² and nonzero modulo p. For p congruent to 3 modulo 4 their total root count is six by pairing h and −h. For p congruent to 1 modulo 4 it is

    r_p(b) = 6 + 2 chi_p(b) (1+chi_p(2)+chi_p(3)),

where chi is the Legendre symbol. This also handles p=5, as distinct targets modulo 25 give disjoint root sets there.

**Bounding the decimal.** For b≤16,777,216 the accompanying program sums the local products. It uses cutoffs 36,000, 1,500, 160 and 48 on the consecutive ranges ending at 4,096, 65,536, 1,048,576 and 16,777,216. Each truncated product Q bounds the true product above, and Q times (1−12 sum_{p>P}p^(−2)) bounds it below. The latter tail is bounded by summing primes through two million and adding 1/2,000,000.

For b>B beyond the final range, upper-bound the summand by b^(−3/2) times the product of the factors at 2,3,5, set to zero when b is divisible by 4,9,25. This multiplier is 900-periodic. If its mean is mu, splitting into full blocks bounds the tail by mu(2/sqrt(B)+900/B^(3/2)). For the denominator, bracket each zeta series by summing through one million and bounding its tail by the lower and upper integrals. Together these give

    0.22680 < C < 0.22688.

The script uses positive binary64 summands and allows 10^(−7) of additional margin on both sides. For the finite arithmetic, each local factor is at least 1/2 except the case p=3 where it is 5/9 or 1. The relative error of a computed local factor is below 6 machine epsilons. Fewer than 4,000 such factors are multiplied per summand. Positive sums of at most 2,000,000 terms have relative rounding error below 5·10^(−10) even for sequential addition, and the sums over batches have fewer than 300 terms. These tolerances fit inside the stated margin. The density formula itself is independent of this numerical evaluation. This is an AI-assisted proof note for independent review.


## Reproduce

- `python batch1-density-check.py` (NumPy)
