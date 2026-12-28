# Erdős problem #707 — Sidon 4-sets of diameter ≤ 40 in perfect difference sets

Finite partial result only. This does not solve Erdős problem #707, is
not prize-eligible, and says nothing about diameter > 40, orders
q > 127, or non-Singer perfect difference sets of order > 37.

## Problem and prior work (declared)

Erdős problem #707 ($1000 prize) asks whether every finite Sidon set
extends to a perfect difference set (PDS) modulo q²+q+1. The general
statement is false: Alexeev–Mixon (arXiv:2510.19804; PNAS 2026) showed
{1,2,4,8,13} does not extend, and Hall (1947) had {1,3,9,10,13}.
Size ≤ 3 always extends (Sawin); size 4 remains open. Mueller showed
A={0,1,3,11} and B={0,1,4,11}, with all dilations/reflections, embed
in no Singer (Desarguesian) PDS of any order. Tong Niu's
arXiv:2604.25214 (withdrawn as duplicating Mueller) reported counts of
extending size-4 sets in [0,N], N≤50, but no per-order table.
David Balsa's earlier censuses decided embeddability for the 401
four-element Sidon sets of diameter ≤ 20, for prime-power orders
q ≤ 11 by brute force (Erdős Problem a Day submission 6iqfuf, VERIFIED
2026-12-26) and then exactly for q ≤ 37 plus Singer-only q ≤ 71
(erdos-707-sidon-pds-q37, 2026-12-27): 20 sets embed for no q ≤ 37,
and after Singer q ≤ 71 only A, B and {0,4,7,13} remained.

Novelty check 2026-12-28, before computing and before publishing:
OEIS A333852 entry, Links and b-file (Singer representatives; no
embeddability census located there), OEIS search for the Sidon 4-set
count (no census located), Zenodo/DataCite searches for Erdős #707
(no per-order diameter-40 census located), Erdős Problem a Day
December 2026 submissions on #707 (only the diameter ≤ 20 censuses
above), teorth/erdosproblems discussion (Alexeev–Mixon, Mueller).
Negative searches are not a priority proof.

## Claim

For the 4203 four-element Sidon sets {0,a,b,d}, d ≤ 40, up to
translation and reflection, embeddability in a PDS of prime-power
order q (the image of S in Z_{q²+q+1} contained in a PDS, elements
distinct mod q²+q+1) is decided for every prime power q ≤ 37.
Embeddable counts (of 4203):

| q | 3 | 4 | 5 | 7 | 8 | 9 | 11 | 13 | 16 | 17 | 19 | 23 | 25 | 27 | 29 | 31 | 32 | 37 |
|---|---|---|---|---|---|----|----|----|----|----|----|----|----|----|----|----|----|----|
| # | 234 | 148 | 646 | 565 | 339 | 415 | 836 | 685 | 127 | 1043 | 658 | 922 | 306 | 394 | 984 | 764 | 186 | 660 |

Exactly **310** of the 4203 sets embed for no prime power q ≤ 37
(listed in results.json).

Supplementary Singer-only data (yes = explicit witness, unconditional;
no = not contained in any affine image of the Singer PDS, with no
uniqueness assertion) for prime powers 41 ≤ q ≤ 127: embeddable
counts are, for q = 41,43,47,49,53,59,61,64,67,71,73,79,81,83,89,
97,101,103,107,109,113,121,125,127 respectively
1156, 802, 1077, 370, 930, 1218, 739, 135, 718, 1132, 795, 674, 187,
1140, 1134, 837, 1182, 823, 1001, 706, 1070, 327, 410, 775.

After Singer q ≤ 127 exactly **six** of the 4203 sets have embedded
in no Singer PDS tested, and they are exactly Mueller's pair and its
dilations by 2 and 3:
{0,1,3,11}, {0,1,4,11}, {0,2,6,22}, {0,2,8,22}, {0,3,9,33},
{0,3,12,33}. In particular {0,4,7,13}, the last non-Mueller survivor
at diameter ≤ 20 / Singer q ≤ 71, does embed for some Singer
41 < q ≤ 127 (see table.csv), and no new candidate counterexample
of diameter ≤ 40 appears. No claim is made that the six fail for
non-Singer PDS of order > 37 (for A, B and their dilations Mueller's
argument already excludes every Singer order).

The diameter ≤ 20 subcensus reproduces the previously published
counts exactly for every q ≤ 71 (checked in verify.py).

## Method and the external theorem it rests on

Singer PDS D_q ⊂ Z_v, v=q²+q+1, is constructed as trace-zero
exponents in GF(p^{3e}), q=p^e (census.py), and checked directly to
be a PDS. S embeds in an affine image of D_q iff uS+t ⊆ D_q for some
unit u mod v and shift t. The exhaustive search (embed.c) fixes
t=d₀∈D_q and t+ua=d₁∈D_q, solves ua=d₁−d₀ (mod v) completely (all
residue classes, unit filter), and tests the remaining two points;
every embedding arises this way. A witness (u,t) is recorded for
every yes; the containing PDS is u⁻¹(D_q−t).

Exactness of the *no* answers for q ≤ 37 rests on the external
theorem of Huang–Schmidt (2009): every cyclic projective plane of
order ≤ 37 is Desarguesian, i.e. every cyclic planar difference set
of order q ≤ 37 is equivalent (multiplier + translate) to a Singer
set. That theorem is cited, not reproved here. Yes answers and all
Singer-only statements are unconditional.

## Verification

verify.py (independent second implementation): set enumeration from
the definition; every Singer set checked to be a PDS; every recorded
witness checked directly (unit u, uS+t ⊆ D_q); counts recount;
bitmask-rotation embedding test (a different algorithm) agrees on
all 4203 sets for every exact q ≤ 37, on the 6 survivors at every
Singer q ≤ 127, and on a deterministic sample of 150 sets at every
Singer q > 37; diameter ≤ 20 counts match the prior published table;
negative controls (tampered witness, non-Sidon set, Mueller pair,
{0,1,3,7} embedding at q=8). Clean-copy run: see run.sh.

## Reproduce

    ./run.sh        # census.py (nice -n 10) then verify.py

## Disclosure

AI assistance by Muse (Meta) Spark 1.3 wrote and ran the code and
checks. David Balsa authorised this work and publication and did not
personally check the mathematics. Not peer reviewed.
Publication consent: yes.
Signed: David Balsa <davidbp87@gmail.com> (GitHub davidbp87-droid).
