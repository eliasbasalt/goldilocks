# An independent check of test-vectors.json using Python's arbitrary-precision integers, so the
# vectors are verified by code that shares nothing with the Rust crate.
# Run with `python3 scripts/check_vectors.py test-vectors.json`.

import json
import sys

v = json.load(open(sys.argv[1]))
p = v["p"]
assert p == 2**64 - 2**32 + 1

for k, w in enumerate(v["roots_of_unity"]):
    assert w == pow(7, (p - 1) >> k, p), f"root of unity 2^{k}"
    assert pow(w, 2**k, p) == 1 and (k == 0 or pow(w, 2 ** (k - 1), p) != 1), f"order of 2^{k} root"

for a, b, c in v["products"]:
    assert (a * b) % p == c, f"{a} * {b}"

xs, invs = v["inverses"]
for x, inv in zip(xs, invs):
    assert (x * inv) % p == 1 and inv == pow(x, p - 2, p), f"inverse of {x}"

coeffs, evals = v["ntt"]
n = len(coeffs)
w = v["roots_of_unity"][n.bit_length() - 1]
for i, e in enumerate(evals):
    assert e == sum(c * pow(w, i * j, p) for j, c in enumerate(coeffs)) % p, f"ntt point {i}"

print(f"{len(v['roots_of_unity'])} roots, {len(v['products'])} products, {len(xs)} inverses and an {n}-point NTT all match")
