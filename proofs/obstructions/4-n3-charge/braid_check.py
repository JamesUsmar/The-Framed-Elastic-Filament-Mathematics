"""Exact check of the braid identities used in Section 5 of the paper, by Artin's action of B_N on the free group F_N.

What it is for: obstruction 4 of Section 6 (N = 3 selection). ``note.md`` (Lemma C1) proves delta_3^3 = Delta^2 =
eta_3^2 in B_3 from the braid relation; this script checks the same identities, and their analogues for N = 2..6,
independently, in a representation in which a false identity would be seen to fail.

Method: B_N acts on the free group F_N = <x_1..x_N> by sigma_i: x_i -> x_i x_{i+1} x_i^{-1}, x_{i+1} -> x_i, the
other generators fixed (Artin's representation). The action is by automorphisms, so a braid word is represented by
the N reduced words that are the images of x_1..x_N; two braid words that are equal in B_N have equal images (this
direction needs only that the map respects the braid relations, which step 1 checks). The converse, faithfulness,
is Artin's theorem (quoted from memory, not verified here); it is what makes the check sharp, and it is NOT used by
the proof in the note. All arithmetic is exact (reduced words of integers); nothing is floating point.

Steps: 1. the map respects sigma_i sigma_j = sigma_j sigma_i (|i-j| > 1) and the braid relation, N = 3..6.
2. In B_3: delta^3 = Delta^2 = eta^2 with delta = sigma_2 sigma_1, eta = Delta = sigma_1 sigma_2 sigma_1; Delta^2
acts as conjugation by x_1 x_2 x_3 (or its inverse), so it commutes with everything; Delta^2 is not the identity;
delta != eta, delta^3 != delta^2 (controls that must fail to be equal).
3. For N = 2..6: delta_N^N = Delta_N^2 and epsilon_N^(N-1) = Delta_N^2 with epsilon_N = delta_N sigma_1, so the full
twist has an N-th root and an (N-1)-th root in every B_N; and no smaller positive power of delta_N or epsilon_N is
the full twist. 4. The permutation and exponent sum of each word, for the record.

What it reads: nothing. What it writes: its log to standard output (kept in ``run.txt``).
How it is run: ``python proofs/obstructions/4-n3-charge/braid_check.py``. Guards: it stops with ``GuardError`` when
any identity fails or any control passes.
"""
from __future__ import annotations


class GuardError(RuntimeError):
    """A check that the note relies on has failed."""


def reduce(word):
    """Freely reduce a word, given as a list of non-zero integers (k for x_k, -k for its inverse)."""
    out = []
    for g in word:
        if out and out[-1] == -g:
            out.pop()
        else:
            out.append(g)
    return tuple(out)


def inverse(word):
    """The inverse of a word."""
    return tuple(-g for g in reversed(word))


def sigma(n, i, sign=1):
    """The automorphism of F_n given by sigma_i (sign = 1) or its inverse (sign = -1), as the images of x_1..x_n."""
    img = {k: (k,) for k in range(1, n + 1)}
    if sign == 1:
        img[i] = (i, i + 1, -i)
        img[i + 1] = (i,)
    else:
        img[i] = (i + 1,)
        img[i + 1] = (-(i + 1), i, i + 1)
    return img


def apply(aut, word):
    """The image of a word under an automorphism."""
    out = []
    for g in word:
        out.extend(aut[g] if g > 0 else inverse(aut[-g]))
    return reduce(out)


def compose(a, b):
    """The automorphism 'a, then b' (x -> b(a(x)))."""
    return {k: apply(b, a[k]) for k in a}


def braid(n, letters):
    """The automorphism of a braid word, a sequence of non-zero integers (i for sigma_i, -i for its inverse)."""
    aut = {k: (k,) for k in range(1, n + 1)}
    for s in letters:
        aut = compose(aut, sigma(n, abs(s), 1 if s > 0 else -1))
    return aut


def delta(n):
    """delta_N = sigma_{N-1} ... sigma_1."""
    return list(range(n - 1, 0, -1))


def half_twist(n):
    """Delta_N = (sigma_1 ... sigma_{N-1})(sigma_1 ... sigma_{N-2}) ... (sigma_1)."""
    out = []
    for top in range(n - 1, 0, -1):
        out.extend(range(1, top + 1))
    return out


def permutation(n, letters):
    """The permutation of a braid word (positions exchanged letter by letter)."""
    p = list(range(1, n + 1))
    for s in letters:
        i = abs(s)
        p[i - 1], p[i] = p[i], p[i - 1]
    return p


def need(cond, text):
    """Stop unless a condition holds; print the line otherwise."""
    if not cond:
        raise GuardError(text)
    print("  ok   " + text)


def main():
    print("braid_check.py: exact checks in Artin's representation of B_N on the free group F_N")
    print("1. the representation respects the defining relations")
    for n in range(3, 7):
        ident = braid(n, [])
        for i in range(1, n):
            need(braid(n, [i, -i]) == ident, f"N={n}: sigma_{i} sigma_{i}^-1 acts as the identity")
            for j in range(i + 2, n):
                need(braid(n, [i, j]) == braid(n, [j, i]), f"N={n}: sigma_{i} sigma_{j} = sigma_{j} sigma_{i}")
        for i in range(1, n - 1):
            need(braid(n, [i, i + 1, i]) == braid(n, [i + 1, i, i + 1]),
                 f"N={n}: sigma_{i} sigma_{i+1} sigma_{i} = sigma_{i+1} sigma_{i} sigma_{i+1}")
    print("2. B_3")
    d, eta = [2, 1], [1, 2, 1]
    full = braid(3, eta + eta)
    need(braid(3, d * 3) == full, "delta_3^3 = Delta^2 (delta_3 = sigma_2 sigma_1, Delta = sigma_1 sigma_2 sigma_1)")
    need(braid(3, half_twist(3)) == braid(3, eta), "eta_3 = sigma_1 sigma_2 sigma_1 is the half twist Delta")
    c = (1, 2, 3)
    conj = {k: reduce(c + (k,) + inverse(c)) for k in (1, 2, 3)}
    conj_inv = {k: reduce(inverse(c) + (k,) + c) for k in (1, 2, 3)}
    need(full in (conj, conj_inv), "Delta^2 acts on F_3 as conjugation by x_1 x_2 x_3 or its inverse")
    print("       images under Delta^2:", {k: full[k] for k in full})
    for i in (1, 2):
        need(braid(3, [i] + eta + eta) == braid(3, eta + eta + [i]), f"Delta^2 commutes with sigma_{i}")
    need(full != braid(3, []), "control: Delta^2 is not the identity")
    need(braid(3, d) != braid(3, eta), "control: delta_3 != eta_3")
    need(braid(3, d * 3) != braid(3, d * 2), "control: delta_3^3 != delta_3^2")
    need(braid(3, d * 2) != braid(3, eta), "control: delta_3^2 != Delta")
    print("3. roots of the full twist in B_N, N = 2..6")
    for n in range(2, 7):
        h = half_twist(n)
        full = braid(n, h + h)
        dn = delta(n)
        need(braid(n, dn * n) == full, f"N={n}: delta_N^{n} = Delta^2")
        for k in range(1, n):
            need(braid(n, dn * k) != full, f"N={n}: control, delta_N^{k} != Delta^2")
        if n >= 3:
            en = dn + [1]
            need(braid(n, en * (n - 1)) == full, f"N={n}: epsilon_N^{n-1} = Delta^2 (epsilon_N = delta_N sigma_1)")
            for k in range(1, n - 1):
                need(braid(n, en * k) != full, f"N={n}: control, epsilon_N^{k} != Delta^2")
        print(f"       N={n}: permutation of delta_N {permutation(n, dn)}, exponent sums: delta_N^{n} {n*(n-1)},"
              f" Delta^2 {2*len(h)}" + (f", epsilon_N^{n-1} {(n-1)*n}" if n >= 3 else ""))
    print("braid_check.py: all checks passed")


if __name__ == "__main__":
    main()
