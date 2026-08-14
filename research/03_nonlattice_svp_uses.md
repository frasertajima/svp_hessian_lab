# Where SVP/CVP shows up outside cryptography

From this lab's originating conversation. **Caveat on sourcing:** these citations are recalled
from general/training knowledge, not fetched and verified live in this session — treat author/year
attributions as "well-established, standard references in each field" rather than independently
re-confirmed primary sources. If any of this becomes load-bearing for a real decision, verify the
specific citation first.

## Wireless communications — MIMO sphere decoding

Maximum-likelihood detection of transmitted symbols in a MIMO (multiple-input multiple-output)
wireless channel is exactly a **closest vector problem**: the receiver knows a noisy linear
combination of transmitted integer/QAM symbols through a known channel matrix, and must find the
closest point in the resulting lattice. The **sphere decoder** (Fincke-Pohst algorithm, adapted for
communications by Viterbo & Boutros, late 1990s) searches only lattice points within a bounded
radius of the received signal — structurally the same branch-and-bound enumeration family as exact
SVP/CVP solvers. **LLL-lattice-reduction-aided detection** (e.g. Wübben et al.) pre-reduces the
channel-matrix lattice basis before detection, directly reusing lattice-reduction machinery from
the cryptanalysis literature. This runs in real hardware today — 4G/5G MIMO receivers and WiFi
implementations use variants of this.

## GNSS/GPS — carrier-phase integer ambiguity resolution (LAMBDA method)

High-precision GNSS positioning (survey-grade GPS, RTK) resolves an **integer ambiguity** in the
carrier-phase measurement — the receiver knows the fractional part of a wavelength-scale distance
but not the integer number of whole wavelengths. This is formulated as an **integer least-squares
problem**, equivalent to a closest-vector problem on a lattice defined by the covariance structure
of the float solution. The standard solution, the **LAMBDA method** (Teunissen, 1990s), decorrelates
the ambiguity lattice basis (conceptually similar to LLL reduction) before a bounded search —
another real-world, non-cryptographic, production application of lattice reduction + CVP-style
search, running in every RTK-capable GNSS receiver.

## Experimental mathematics — integer relation detection (PSLQ)

Given real numbers x_1,...,x_n, finding integers a_1,...,a_n (not all zero) with Σa_ix_i ≈ 0 is an
**integer relation detection** problem, solvable by constructing a suitable lattice and finding a
short vector in it (LLL-based approaches) or via the specialized PSLQ algorithm (Ferguson & Bailey).
This has been used to discover closed-form mathematical identities computationally — most famously
the **BBP formula for π** (Bailey, Borwein, Plouffe, 1997), found by an integer-relation search over
digit-extraction candidate formulas. A genuinely non-crypto instance where "search for a short/exact
lattice vector" *is* the actual computational task, not a side effect.

## Materials science / crystallography — lattice cell reduction

Determining the reduced (canonical) unit cell of a crystal from diffraction data is a **shortest
basis vectors** problem — the classical **Niggli reduction** algorithm (and its modern
implementations in crystallography software) finds a canonically-reduced basis for the crystal
lattice, conceptually the same object (shortest generating vectors of a lattice) that SVP algorithms
compute, though at much smaller dimension (n=3) where brute-force/classical reduction suffices.

## Machine learning — lattice vector quantization for LLM weight compression

Recent post-training quantization methods for large language model weights round weight blocks to
points on a **fixed lattice codebook** rather than a scalar grid, because lattice codebooks (e.g.
the E8 lattice) pack points more efficiently in high dimensions than independent per-coordinate
rounding. **QuIP#** (Tseng et al., 2024) uses E8-lattice-based vector quantization; **AQLM**
(Egiazarian et al., 2024) uses additive lattice codebooks. Because the codebook lattice is *fixed
and small* (not an arbitrary basis to be discovered), this is closest-lattice-point decoding, not
general SVP — but it's the same underlying search primitive (nearest point in a lattice) and is
directly relevant to the ML/GPU-adjacent domains this codebase already works in.

## Takeaway for this lab

None of these are a plug-in fit for this codebase's current projects (no MIMO, GNSS, or LLM
quantization work in `PROJECTS.md` as of 2026-08-13). The closest conceptual neighbors are: GNSS
ambiguity resolution (numerical-solver-shaped, MPDOK-adjacent) and LLM weight lattice quantization
(engine-shaped, tensor-core-engine-adjacent, if a compression angle were ever wanted). Recorded here
so a future project that does touch one of these domains has this lab's mid-point-Hessian machinery
ready to reuse rather than rediscovering the connection from scratch.
