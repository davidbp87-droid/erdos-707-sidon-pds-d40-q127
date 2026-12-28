#!/usr/bin/env python3
"""Independent verification of results.json (Erdos #707, diameter<=40).

Second implementation of the embedding test: bitmask rotations.
S={0,a,b,d} embeds in an affine image of Singer D (mod v) iff for some
unit u, R[0] & R[ua] & R[ub] & R[ud] is nonempty, where R[x]={t: t+x in D}.
This is run for ALL sets and ALL exact q<=37, for the 6 Singer survivors
at every q<=127, and for a deterministic sample at Singer q>37.
All recorded witnesses are checked directly; Singer sets are checked to
be perfect difference sets from the definition; the diameter<=20
subcensus is checked against the previously published counts
(erdos-707-sidon-pds-q37).  Negative controls must be rejected.
"""
import json, math, os, random, sys

here = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(here, "results.json")))
QS_EXACT, QS_SINGER = R["qs_exact"], R["qs_singer"]
rows = R["rows"]

# 1. Set enumeration from the definition
def sidon_sets(dmax):
    out = []
    for a in range(1, dmax):
        for b in range(a + 1, dmax):
            for d in range(b + 1, dmax + 1):
                S = (0, a, b, d)
                if len({S[i] - S[j] for i in range(4) for j in range(4)
                        if i != j}) != 12:
                    continue
                if S <= (0, d - b, d - a, d):
                    out.append(list(S))
    return out

assert sidon_sets(R["dmax"]) == [r["set"] for r in rows], "set list"
assert len(rows) == R["n_sets"] == 4203
print("sets ok:", len(rows))

# 2. Singer sets are PDS; witnesses valid; counts recount
for q in QS_EXACT + QS_SINGER:
    D = R["singer_sets"][str(q)]
    v = q * q + q + 1
    assert len(D) == q + 1 and len(set(D)) == q + 1
    assert sorted((a - b) % v for a in D for b in D if a != b) == \
        list(range(1, v)), ("PDS", q)
    Dset = set(D)
    c = 0
    for r in rows:
        w = r["witnesses"].get(str(q))
        listed = q in (r["exact_q_le_37"] + r["singer_q_41_127"])
        assert (w is not None) == listed, (q, r["set"])
        if w:
            u, t = w
            assert math.gcd(u, v) == 1
            assert all((t + u * s) % v in Dset for s in r["set"]), \
                ("witness", q, r["set"])
            c += 1
    assert c == R["counts"][str(q)], ("count", q)
print("PDS + witnesses + counts ok")

# 3. Second-implementation embedding test (bitmask rotations)
def embed_bitmask(S, D, v):
    if len({s % v for s in S}) < 4:
        return False
    mask = 0
    for d in D:
        mask |= 1 << d
    full = (1 << v) - 1
    def rot(s):
        s %= v
        return ((mask >> s) | (mask << (v - s))) & full if s else mask
    Rm = [rot(x) for x in range(v)]
    a, b, d = S[1], S[2], S[3]
    for u in range(1, v):
        if math.gcd(u, v) != 1:
            continue
        if Rm[0] & Rm[u * a % v] & Rm[u * b % v] & Rm[u * d % v]:
            return True
    return False

for q in QS_EXACT:
    D, v = R["singer_sets"][str(q)], q * q + q + 1
    for r in rows:
        assert embed_bitmask(r["set"], D, v) == \
            (str(q) in r["witnesses"]), ("bitmask exact", q, r["set"])
    print("bitmask all sets q=%d ok" % q, flush=True)

survivors = [list(s) for s in R["none_singer_q_le_127"]]
assert survivors == [[0,1,3,11],[0,1,4,11],[0,2,6,22],[0,2,8,22],
                     [0,3,9,33],[0,3,12,33]], survivors
for q in QS_SINGER:
    D, v = R["singer_sets"][str(q)], q * q + q + 1
    for S in survivors:
        assert not embed_bitmask(S, D, v), ("survivor", q, S)
print("6 survivors embed in no Singer q<=127 (bitmask) ok")

rng = random.Random(707)
sample = rng.sample(rows, 150)
for q in QS_SINGER:
    D, v = R["singer_sets"][str(q)], q * q + q + 1
    for r in sample:
        assert embed_bitmask(r["set"], D, v) == \
            (str(q) in r["witnesses"]), ("bitmask sample", q, r["set"])
print("bitmask sample 150 sets x Singer q>37 ok")

# 4. Diameter<=20 subcensus vs previously published counts (q37 package)
prior = {3:32,4:20,5:84,7:68,8:34,9:44,11:100,13:64,16:17,17:109,
         19:71,23:100,25:29,27:43,29:90,31:72,32:20,37:67,
         41:115,43:67,47:103,49:40,53:87,59:130,61:81,64:13,67:75,71:110}
sub = [r for r in rows if r["set"][3] <= 20]
assert len(sub) == 401
for q, c in prior.items():
    assert sum(1 for r in sub if str(q) in r["witnesses"]) == c, ("prior", q)
assert sum(1 for r in sub if not r["exact_q_le_37"]) == 20
print("diameter<=20 subcensus matches prior published counts ok")

# 5. Headline recounts
none_exact = [r["set"] for r in rows if not r["exact_q_le_37"]]
assert none_exact == R["none_exact_q_le_37"] and len(none_exact) == 310
none_singer = [r["set"] for r in rows
               if not r["exact_q_le_37"] and not r["singer_q_41_127"]]
assert none_singer == survivors
# survivors are exactly Mueller's pair and its dilations by 2 and 3
base = [[0,1,3,11],[0,1,4,11]]
assert sorted(survivors) == sorted(
    [k * x for x in S] for S in base for k in (1, 2, 3))
print("headline: 310 none exact q<=37; 6 none Singer q<=127 "
      "(Mueller pair x {1,2,3}) ok")

# 6. Negative controls
D37, v37 = R["singer_sets"]["37"], 37 * 37 + 37 + 1
# tampered witness must fail containment
r0 = next(r for r in rows if "37" in r["witnesses"])
u, t = r0["witnesses"]["37"]
bad = [s for s in range(v37)
       if not all((s + u * x) % v37 in set(D37) for x in r0["set"])]
assert bad, "tampered-witness control vacuous"
# non-Sidon set is not in the census
assert [0, 1, 2, 4] not in [r["set"] for r in rows]
# Mueller pair: no embedding at any tested q (already checked); a set
# known to embed must be found by the bitmask test
assert embed_bitmask([0, 1, 3, 7], R["singer_sets"]["8"], 73)
assert not embed_bitmask([0, 1, 3, 11], D37, v37)
print("negative controls ok")
print("ALL CHECKS PASS")
