#!/usr/bin/env python3
"""Erdos #707: embeddability of Sidon 4-sets of diameter <= 40 in perfect
difference sets (PDS) of prime-power order q <= 37 (exact, via the
Huang-Schmidt uniqueness theorem for q <= 37, cited not reproved), plus
Singer-only data for prime powers 41 <= q <= 127 (yes = explicit witness,
unconditional; no = not in any affine image of the Singer PDS, with no
uniqueness assertion for q > 37).

Singer PDS D_q in Z_v, v = q^2+q+1, is built as trace-zero exponents in
GF(p^{3e}), q = p^e, and checked directly to be a PDS.  A set
S = {0,a,b,d} embeds iff uS+t subset D_q for some unit u mod v and shift t
(and the elements of S are distinct mod v).  The search (embed.c) fixes
t = d0 in D_q and t+u*a = d1 in D_q, solves u*a = d1-d0 (mod v) completely
(all residue classes, unit filter), and tests the remaining two points;
every embedding arises this way, so the search is exhaustive.
Witnesses are recorded as (u,t); the containing PDS is u^{-1}(D_q - t).
"""
import json, math, os, random, subprocess, sys

DMAX = 40
QS_EXACT = [3,4,5,7,8,9,11,13,16,17,19,23,25,27,29,31,32,37]
QS_SINGER = [41,43,47,49,53,59,61,64,67,71,73,79,81,83,89,97,101,103,
             107,109,113,121,125,127]

def prime_power(q):
    for p in range(2, q + 1):
        if q % p == 0:
            e, x = 0, q
            while x % p == 0:
                x //= p; e += 1
            assert x == 1
            return p, e
    raise ValueError(q)

# --- polynomials over F_p as coeff lists (low first) ---
def ptrim(a):
    a = a[:]
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a

def pmod(a, mod, p):
    a = [c % p for c in a]
    dm = len(mod) - 1
    inv_lead = pow(mod[-1], -1, p)
    while len(a) - 1 >= dm and any(a):
        d = len(a) - 1 - dm
        f = a[-1] * inv_lead % p
        for i in range(dm + 1):
            a[d + i] = (a[d + i] - f * mod[i]) % p
        a = ptrim(a)
    return ptrim(a)

def pmulmod(a, b, mod, p):
    prod = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            prod[i + j] = (prod[i + j] + x * y) % p
    return pmod(prod, mod, p)

def ppowmod(a, e, mod, p):
    r = [1]
    while e:
        if e & 1:
            r = pmulmod(r, a, mod, p)
        a = pmulmod(a, a, mod, p)
        e >>= 1
    return r

def pgcd(a, b, p):
    a, b = ptrim([c % p for c in a]), ptrim([c % p for c in b])
    while any(b):
        a, b = b, pmod(a, b, p)
    return a

def irreducible(p, n):
    """Monic irreducible degree-n poly over F_p via Rabin's test,
    deterministic pseudo-random candidate order."""
    if n == 1:
        return [0, 1]
    # prime divisors of n
    divs, x = [], n
    d = 2
    while d * d <= x:
        if x % d == 0:
            divs.append(d)
            while x % d == 0:
                x //= d
        d += 1
    if x > 1:
        divs.append(x)
    rng = random.Random(12345 + 1000 * p + n)
    for _ in range(100000):
        mod = [rng.randrange(p) for _ in range(n)] + [1]
        if mod[0] == 0:
            continue
        # x^{p^n} == x (mod mod)
        if ppowmod([0, 1], p ** n, mod, p) != [0, 1]:
            continue
        ok = True
        for l in divs:
            h = ppowmod([0, 1], p ** (n // l), mod, p)
            h = ptrim([(h[i] if i < len(h) else 0) - (1 if i == 1 else 0)
                       for i in range(max(len(h), 2))])
            h = [c % p for c in h]
            if len(pgcd(mod, h, p)) > 1:
                ok = False
                break
        if ok:
            return mod
    raise RuntimeError("no irreducible found")

class GF:
    """GF(p^n), elements packed base p."""
    def __init__(self, p, n):
        self.p, self.n = p, n
        self.mod = irreducible(p, n)
    def coeffs(self, a):
        c = []
        for _ in range(self.n):
            c.append(a % self.p); a //= self.p
        return c
    def pack(self, c):
        a = 0
        for x in reversed(c):
            a = a * self.p + (x % self.p)
        return a
    def mul(self, a, b):
        return self.pack((pmulmod(self.coeffs(a), self.coeffs(b),
                                   self.mod, self.p) + [0] * self.n)[:self.n])
    def pow(self, a, e):
        r = 1
        while e:
            if e & 1:
                r = self.mul(r, a)
            a = self.mul(a, a); e >>= 1
        return r
    def add(self, a, b):
        ca, cb = self.coeffs(a), self.coeffs(b)
        return self.pack([(x + y) % self.p for x, y in zip(ca, cb)])

def factorize(n):
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1; n //= d
        d += 1
    if n > 1:
        f[n] = 1
    return f

def singer(q):
    p, e = prime_power(q)
    gf = GF(p, 3 * e)
    order = p ** (3 * e) - 1
    fac = factorize(order)
    alpha = None
    # try x, x+1, x+2, ... (packed) then small integers
    cands = [p + c for c in range(p)] + list(range(2, 200))
    for cand in cands:
        if cand >= p ** (3 * e):
            continue
        if all(gf.pow(cand, order // r) != 1 for r in fac):
            alpha = cand
            break
    assert alpha is not None, q
    v = q * q + q + 1
    D = []
    x = y = z = 1
    aq, aq2 = gf.pow(alpha, q), gf.pow(alpha, q * q)
    for i in range(v):
        if gf.add(gf.add(x, y), z) == 0:
            D.append(i)
        x = gf.mul(x, alpha); y = gf.mul(y, aq); z = gf.mul(z, aq2)
    assert len(D) == q + 1, (q, len(D))
    diffs = [(a - b) % v for a in D for b in D if a != b]
    assert sorted(diffs) == list(range(1, v)), q
    return D

def sidon_sets(dmax=DMAX):
    out = []
    for a in range(1, dmax):
        for b in range(a + 1, dmax):
            for d in range(b + 1, dmax + 1):
                S = (0, a, b, d)
                diffs = [S[i] - S[j] for i in range(4) for j in range(4)
                         if i != j]
                if len(set(diffs)) != 12:
                    continue
                refl = (0, d - b, d - a, d)
                if S <= refl:
                    out.append(S)
    return out

def main():
    here = os.path.dirname(os.path.abspath(__file__))
    sets = sidon_sets()
    print("Sidon 4-sets diameter<=%d (up to translation/reflection): %d"
          % (DMAX, len(sets)), flush=True)
    singer_sets = {}
    for q in QS_EXACT + QS_SINGER:
        singer_sets[q] = singer(q)
        print("Singer q=%d v=%d ok" % (q, q * q + q + 1), flush=True)
    # write embed.c input: sets, then per q the Singer set
    inp = os.path.join(here, "embed_input.txt")
    with open(inp, "w") as f:
        f.write("%d\n" % len(sets))
        for S in sets:
            f.write("%d %d %d\n" % (S[1], S[2], S[3]))
        f.write("%d\n" % len(QS_EXACT + QS_SINGER))
        for q in QS_EXACT + QS_SINGER:
            D = singer_sets[q]
            f.write("%d %d %s\n" % (q, len(D), " ".join(map(str, D))))
    exe = os.path.join(here, "embed")
    subprocess.run(["cc", "-O2", "-o", exe, os.path.join(here, "embed.c")],
                   check=True)
    outp = os.path.join(here, "embed_output.txt")
    subprocess.run([exe, inp, outp], check=True)
    # output lines: q idx u t   (u=-1 if no embedding)
    wit = {}
    with open(outp) as f:
        for line in f:
            q, idx, u, t = map(int, line.split())
            if u >= 0:
                wit[(q, idx)] = [u, t]
    rows, counts = [], {}
    for q in QS_EXACT + QS_SINGER:
        c = sum(1 for i in range(len(sets)) if (q, i) in wit)
        counts[q] = c
        print("q=%d embeddable %d/%d" % (q, c, len(sets)), flush=True)
    for i, S in enumerate(sets):
        row = {"set": list(S)}
        row["exact_q_le_37"] = [q for q in QS_EXACT if (q, i) in wit]
        row["singer_q_41_127"] = [q for q in QS_SINGER if (q, i) in wit]
        row["witnesses"] = {str(q): wit[(q, i)]
                            for q in QS_EXACT + QS_SINGER if (q, i) in wit}
        rows.append(row)
    none_exact = [r["set"] for r in rows if not r["exact_q_le_37"]]
    none_singer = [r["set"] for r in rows
                   if not r["exact_q_le_37"] and not r["singer_q_41_127"]]
    print("embed for no exact q<=37:", len(none_exact))
    print("embed for no Singer q<=127:", len(none_singer), none_singer)
    with open(os.path.join(here, "results.json"), "w") as f:
        json.dump({"dmax": DMAX, "n_sets": len(sets),
                   "qs_exact": QS_EXACT, "qs_singer": QS_SINGER,
                   "counts": {str(q): counts[q]
                              for q in QS_EXACT + QS_SINGER},
                   "singer_sets": {str(q): singer_sets[q]
                                   for q in QS_EXACT + QS_SINGER},
                   "none_exact_q_le_37": none_exact,
                   "none_singer_q_le_127": none_singer,
                   "rows": rows}, f)
    with open(os.path.join(here, "table.csv"), "w") as f:
        f.write("a,b,d,exact_q_le_37,singer_q_41_127\n")
        for r in rows:
            f.write("%d,%d,%d,%s,%s\n" % (
                r["set"][1], r["set"][2], r["set"][3],
                " ".join(map(str, r["exact_q_le_37"])),
                " ".join(map(str, r["singer_q_41_127"]))))
    print("wrote results.json, table.csv")

if __name__ == "__main__":
    main()
