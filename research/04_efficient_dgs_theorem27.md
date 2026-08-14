# Theorem 2.7's efficient DGS — the combination technique

**Sourcing caveat, stated up front:** Theorem 2.7 in our paper (arXiv:2608.02478v2) is *cited*,
not proved — it's attributed to [2, Theorem 5.11]. **Reference [2], checked directly in the
paper's bibliography (p. 32), is: Aggarwal, Dadush, Regev, Stephens-Davidowitz, "Solving the
shortest vector problem in 2^n time using discrete Gaussian sampling," 47th ACM STOC 2015** —
i.e. the *same* ADRS'15 paper this lab's `02_prior_svp_algorithms.md` already identifies as the
prior-best baseline, not a separate later work. (An earlier draft of this note misattributed it
to "the Aggarwal-Stephens-Davidowitz line of work"; corrected 2026-08-14 after reading the
bibliography page rather than inferring from the citation number.) Notably, that paper's *title*
is literally about discrete Gaussian sampling, which raises confidence that the sample-combination
technique reconstructed below is genuinely the mechanism being cited — though we still have not
read it.

We do not have that source paper locally. What follows is reconstructed from general knowledge of
this literature's technique, not transcribed from a source we read — flagged explicitly so this
module's implementation is understood as "our best-effort reconstruction of a real, named
technique," not a citation-backed reproduction.

## The core exact identity: combining two samples halves the width

Let Λ be a lattice, s>0, and let X, Y be independent samples from the discrete Gaussian D_{Λ,s}.
Condition on the event X ≡ Y (mod 2Λ) (i.e. they land in the same coset of the index-2^n
sublattice 2Λ — exactly the same "parity class" structure this lab's Modules 2-5 already use
constantly). Write Z := (X+Y)/2 and W := (X-Y)/2; since X ≡ Y (mod 2Λ), W ∈ Λ, and since Λ is a
group, Z ∈ Λ too (Z = X - W). The map (X,Y) ↦ (Z,W) is a bijection between {(X,Y) ∈ Λ² : X ≡ Y
(mod 2Λ)} and Λ × Λ.

The Gaussian weight factors exactly under this change of variables:

    ||X||^2 + ||Y||^2 = ||Z+W||^2 + ||Z-W||^2 = 2||Z||^2 + 2||W||^2

so

    rho_s(X) * rho_s(Y) = exp(-pi(||X||^2+||Y||^2)/s^2) = exp(-2*pi*||Z||^2/s^2) * exp(-2*pi*||W||^2/s^2)
                         = rho_{s/sqrt(2)}(Z) * rho_{s/sqrt(2)}(W)

This is an **exact** factorization, not an approximation. Consequently, conditioned on X ≡ Y
(mod 2Λ), Z = (X+Y)/2 is distributed **exactly** as D_{Λ, s/√2} (and independently, W is too).
This is the same "periodicity mod 2Λ" structure our own paper's Hessian-at-the-midpoint trick
exploits (Section 3's F_s(z) is literally L-periodic; here it's a different but related use of the
same mod-2Λ symmetry) — a satisfying connection between the two techniques, not a coincidence: both
come from the same underlying fact that a lattice Gaussian's second-moment/combination structure
is governed by the coset structure of Λ/2Λ.

## The algorithm: repeated narrowing, and a subtlety that isn't obvious until you implement it

Given a pool of samples from D_{Λ,s_current}, the intent is:
1. Pair up samples such that each pair (X,Y) shares a residue mod 2Λ (exactly
   `common/lattice.lattice_coeffs_mod2`, a general form of the labeling already built and verified
   in this lab for Modules 2-5).
2. For each such pair, output Z=(X+Y)/2 — exactly distributed as D_{Λ, s_current/√2}.
3. Repeat, narrowing the width by √2 each round, until reaching the target width s_target.

**This description hides a real subtlety, caught only by implementing and checking against
closed-form theory (see `combination_sampler.py`'s module docstring for the full account):**
"pair up samples that share a coset" can be done two intuitive-looking ways, and only one is
correct. **Bucket the whole pool by coset, then pair everyone within each bucket** (zero waste,
feels efficient) weights each coset's contribution *linearly* in its population — wrong, because
the correct conditional identity (X, Y independent, conditioned on matching coset) requires
*quadratic* weighting: both X and Y must *independently* land in that coset, which happens with
probability (coset mass)², not (coset mass). The only implementation confirmed to match closed-form
theory exactly is **randomly pairing the whole pool without regard to coset, then discarding any
pair that doesn't happen to match**. The acceptance rate is exactly `Σ_c p_c²`, which by
Cauchy-Schwarz is `≥ 2^{-n}` with equality iff cosets carry equal mass — genuinely expensive, and
this (not a simple "pool roughly halves each round" story) is the real content of why the technique
needs a large base pool. A second attempt to avoid that rejection (directly generating a
coset-matched partner for each sample, Module-5 style) was also tried and found to carry its *own*
bias — which turned out, on inspection, to be **the same** linear-vs-quadratic coset weighting.

**Resolution (2026-08-14):** because both biases are *exactly* "coset weighted as `p_c` instead of
`p_c²`", they divide out: importance-weighting each sample by its coset mass `p_c` makes the
zero-rejection version exactly correct while discarding nothing. `p_c` looked intractable on a
general lattice (a theta-function sum) but is computed internally by Klein's algorithm as the
product of its per-coordinate 1D normalizers, and simply wasn't being returned. Implemented in
`prototype/module6_dgs_combination/weighted_combination.py`, verified in `test_weighted.py`
(closed-form agreement to 3e-4 on Z², Klein normalizer vs exact coset mass to 2e-16), and measured
1.6-119x more sample-efficient than rejection with the gap growing in `n`. See that module's
`RESULTS.md` § Resolution.

## What we implement vs. what we don't

- **The combination step itself** — pairing that provably matches the correct coset-conditional
  identity — is implemented in two verified forms (the simple-but-expensive
  random-pair-then-reject reference, and the zero-rejection coset-mass-weighted version that
  supersedes it), both checked against closed-form theory on small cases plus this lab's own
  Hessian-eigenvector diagnostic on real toy lattices.
- **The base case** (how to cheaply generate the WIDE starting pool at s_start) is where the real
  paper's technique likely has its own dedicated trick (sampling is easy when s is wide enough
  relative to the lattice, using techniques the paper doesn't detail either, citing it as prior
  work). We do NOT reconstruct that trick — we bootstrap the wide starting pool using this lab's
  own already-verified GPV/Klein sampler (`common/gaussian.py`), which Module 4 already found works
  fine at any width for our toy dimensions. This is an honest simplification: we're implementing
  and verifying the mathematically interesting RECURSIVE COMBINATION mechanism, not claiming to
  reproduce the paper's full base-case efficiency argument.
- Given Module 4's finding that our GPV sampler has no narrow-width efficiency cliff, we do **not**
  expect a dramatic wall-clock win from chaining it through this combination process at our toy
  scale — the goal here is genuinely educational (verify a real, named technique works as claimed)
  per Fraser's framing, not a repeat of Module 5's search for a performance fix.
