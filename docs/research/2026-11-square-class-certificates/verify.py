"""Unconditional finite certificate for all 32 signed square classes over {2,3,5,7}."""
from itertools import combinations
from math import gcd, isqrt, prod

generators = (-1, 2, 3, 5, 7)
modulus = 8*3*5*7
classes = [prod(c) for n in range(len(generators)+1) for c in combinations(generators,n)]
def signature(d, primes):
    return tuple(pow(d % p,(p-1)//2,p) for p in primes)
primes = []
size = 1
for p in range(3, 101, 2):
    if gcd(p, modulus) != 1 or any(p % j == 0 for j in range(2, isqrt(p)+1)):
        continue
    larger = len({signature(d, primes+[p]) for d in classes})
    if larger > size:
        primes.append(p)
        size = larger
    if size == len(classes):
        break
assert size == 32 and len(primes) == 5
print(f"Five primes {primes} distinguish all {size} signed square classes")
