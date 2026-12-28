# Submission — Erdős problem #707 (finite partial result)

Signed: David Balsa <davidbp87@gmail.com>. Publication consent: yes.
AI disclosure: Muse (Meta) Spark 1.3 wrote and ran the code and
checks; David Balsa authorised publication and did not personally
check the mathematics. Not peer reviewed. This is a finite partial
result only: it does not solve #707 and is not prize-eligible.

Claim: for the 4203 four-element Sidon sets {0,a,b,d} of diameter
d ≤ 40 (up to translation/reflection), embeddability in a perfect
difference set of prime-power order q is decided for every q ≤ 37
(exactness of the no answers via Huang–Schmidt 2009 uniqueness for
q ≤ 37, cited not reproved; yes answers are explicit witnesses).
310 sets embed for no q ≤ 37. Singer-only data for 41 ≤ q ≤ 127
(yes = witness, unconditional; no = not in the Singer PDS, no
uniqueness asserted): after Singer q ≤ 127 exactly six sets remain,
namely Mueller's pair {0,1,3,11}, {0,1,4,11} and their dilations by
2 and 3. No new candidate counterexample of diameter ≤ 40.
Full counts, method, prior work (Alexeev–Mixon, Hall, Mueller, Niu
withdrawn, David Balsa's diameter ≤ 20 censuses) and novelty checks
(OEIS A333852 b-file/Links, Zenodo/DataCite, Erdős Problem a Day
Dec 2026; negative search is not a priority proof) are in README.md.
Verification: verify.py second implementation (bitmask rotations)
plus witness/PDS checks and negative controls; see README.md.
