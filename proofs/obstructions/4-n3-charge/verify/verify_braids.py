"""Independent exact check of the braid statements of ../note.md, by a method other than the attempt's.

What it is for: the adversarial verification of obstruction 4. ../braid_check.py uses Artin's action on the free
group. This script instead (a) checks, as exact identities of matrices over Z[t, 1/t] (sympy), the images in the
unreduced Burau representation of delta_N^N, eps_N^(N-1) and Delta^2 for N = 3..6, with delta_N = sigma_(N-1)...sigma_1,
eps_N = delta_N sigma_1 and Delta the Garside half twist; these are NECESSARY conditions only (Burau is not faithful
for N >= 5); (b) checks the exponent sums, which show unconditionally that no other positive power can equal Delta^2;
(c) checks, in the same representation, each lemma used in the written proof that eps_N^(N-1) = delta_N^N holds in
B_N for every N (the proof itself, by the braid relations alone, is in ../note.md and does not rest on this script).

Reads nothing; writes its log. Run: python proofs/obstructions/4-n3-charge/verify/verify_braids.py
Stops with AssertionError when a check fails.
"""
import sympy as sp

t = sp.symbols("t")


def sigma(i, n):
    m = sp.eye(n)
    m[i - 1, i - 1], m[i - 1, i], m[i, i - 1], m[i, i] = 1 - t, t, 1, 0
    return m


def word(ws, n):
    m = sp.eye(n)
    for i in ws:
        m = m * sigma(i, n)
    return m.applyfunc(sp.expand)


def power(m, k):
    out = sp.eye(m.shape[0])
    for _ in range(k):
        out = (out * m).applyfunc(sp.expand)
    return out


for n in range(3, 7):
    for i in range(1, n - 1):                      # the representation respects the relations
        assert word([i, i + 1, i], n) == word([i + 1, i, i + 1], n)
    for i in range(1, n):
        for j in range(i + 2, n):
            assert word([i, j], n) == word([j, i], n)
    delta = list(range(n - 1, 0, -1))
    eps = delta + [1]
    garside = [j for k in range(n - 1, 0, -1) for j in range(1, k + 1)]      # (s1..s_{n-1})(s1..s_{n-2})...(s1)
    assert len(garside) == n * (n - 1) // 2
    d2 = power(word(garside, n), 2)
    dn = power(word(delta, n), n)
    en = power(word(eps, n), n - 1)
    assert dn == d2 and en == d2, f"N = {n}"
    assert d2 != sp.eye(n)
    for i in range(1, n):
        assert (d2 * sigma(i, n)).applyfunc(sp.expand) == (sigma(i, n) * d2).applyfunc(sp.expand)
    # exponent sums: delta^k has k(n-1), eps^k has k n, Delta^2 has n(n-1)
    assert [k for k in range(1, 4 * n) if k * (n - 1) == n * (n - 1)] == [n]
    assert [k for k in range(1, 4 * n) if k * n == n * (n - 1)] == [n - 1]
    # lemmas of the written proof, with d = sigma_1 ... sigma_(n-1):  d s_i = s_(i+1) d;  s_1 d^2 = d^2 s_(n-1)
    d = word(list(range(1, n)), n)
    for i in range(1, n - 1):
        assert (d * sigma(i, n)).applyfunc(sp.expand) == (sigma(i + 1, n) * d).applyfunc(sp.expand)
    assert (sigma(1, n) * d * d).applyfunc(sp.expand) == (d * d * sigma(n - 1, n)).applyfunc(sp.expand)
    assert power((d * sigma(1, n)).applyfunc(sp.expand), n - 1) == power(d, n)
    # the same lemmas in the note's convention, dd = sigma_(n-1) ... sigma_1:  s_i dd = dd s_(i+1);  dd^2 s_1 = s_(n-1) dd^2
    dd = word(delta, n)
    for i in range(1, n - 1):
        assert (sigma(i, n) * dd).applyfunc(sp.expand) == (dd * sigma(i + 1, n)).applyfunc(sp.expand)
    assert (dd * dd * sigma(1, n)).applyfunc(sp.expand) == (sigma(n - 1, n) * dd * dd).applyfunc(sp.expand)
    assert (dn * sigma(1, n)).applyfunc(sp.expand) == (sigma(1, n) * dn).applyfunc(sp.expand)
    print(f"  ok  N = {n}: Burau images of delta_N^N, eps_N^(N-1) and Delta^2 agree, are central and not the identity; "
          f"exponent sums force the powers N and N-1; lemmas of the general proof hold")
# controls for N = 3
assert word([2, 1], 3) != word([1, 2, 1], 3) and power(word([2, 1], 3), 2) != word([1, 2, 1], 3)
print("  ok  controls: delta_3 != Delta, delta_3^2 != Delta in the Burau image")
print("verify_braids.py: all checks passed")
