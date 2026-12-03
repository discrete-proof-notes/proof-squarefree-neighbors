"""Bounds on the relative density in A401306. Uses NumPy binary64 arithmetic."""
from math import isqrt, sqrt
import numpy as np

blocks = [(4096, 36000), (65536, 1500), (1048576, 160), (16777216, 48)]
top = 2_000_000
sieve = np.ones(top + 1, dtype=bool)
sieve[:2] = False
for p in range(2, isqrt(top) + 1):
    if sieve[p]:
        sieve[p*p::p] = False
primes = np.flatnonzero(sieve)
squarefree = np.ones(blocks[-1][0] + 1, dtype=bool)
for p in primes:
    if p*p >= len(squarefree):
        break
    squarefree[p*p::p*p] = False

def factors(p):
    if p == 2:
        return np.array([1., .5])
    if p == 3 or p % 4 == 3:
        count = np.full(p, 4 if p == 3 else 6, dtype=int)
    else:
        chi = -np.ones(p, dtype=int)
        j = np.arange(1, (p+1)//2, dtype=np.int64)
        chi[j*j % p] = 1
        count = 6 + 2*(chi[1]+chi[2]+chi[3])*chi
    count[0] = 0
    return 1. - count/(p*p)

lower = upper = 0.
lo = 1
for hi, cut in blocks:
    omitted = 12 * (np.sum(1./primes[primes > cut]**2) + 1/top)
    small_primes = [int(p) for p in primes if p <= cut]
    tables = [(p, factors(p)) for p in small_primes]
    block_value = 0.
    for begin in range(lo, hi+1, 65536):
        end = min(begin + 65536, hi + 1)
        b = np.flatnonzero(squarefree[begin:end]) + begin
        weights = 1./(b*np.sqrt(b))
        for p, table in tables:
            weights *= table[b % p]
        block_value += np.sum(weights)
    lower += (1 - omitted) * block_value
    upper += block_value
    lo = hi + 1
end = blocks[-1][0]
residues = np.arange(1, 901)
periodic_bound = np.ones(900)
for p in (2, 3, 5):
    periodic_bound[residues % (p*p) == 0] = 0
    periodic_bound *= factors(p)[residues % p]
tail = (2/sqrt(end) + 900/end**1.5) * periodic_bound.mean()
# D=zeta(3/2)/zeta(3), by the squarefree Euler product. Bound each zeta
# tail between the integrals starting at M+1 and M.
def zeta_bounds(s):
    M = 1_000_000
    x = np.arange(1, M+1, dtype=float)
    v = np.sum(1/(x*np.sqrt(x) if s == 1.5 else x*x*x))
    return v + (M+1)**(1-s)/(s-1), v + M**(1-s)/(s-1)

l1, u1 = zeta_bounds(1.5)
l2, u2 = zeta_bounds(3)
print('density range',lower/(u1/l2)-1e-7,(upper+tail)/(l1/u2)+1e-7)
