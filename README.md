# PC-141 (YM-C7): Center-Neutral SO(3) Perimeter Lower Bound and Quantitative Weak-Coupling Exponents

[Paper](output/pdf/YM-C7-slice.pdf) and [source](PROOF.md). For the defining SO(3) Wilson action, counting elementary squares once, this verifies the conditional bound of YM-C7, gives a construction of a symmetric infinite-volume state without a common-limit assumption, and obtains a weak-coupling perimeter coefficient of order at most $b^{-1/d}$ for $d\ge5$ and $b^{-1/3}$ for $d=3,4$ at $b\ge1$. It also excludes an exceptional set at small $b$ in the ordered static-potential assertion of YM-B17.

The gluing method and the prior conditional perimeter theorem are due to Ron Nissim, cited by pinned revision in the paper. The two-time frequency argument adapts companion SU(2) work. All proofs needed for this result are included in the paper. Its conclusions concern the constructed state and the specified common limit when it exists. There is no general assertion about every Gibbs state, no continuum claim, and no check of the separate Lean files.

## Local verification

Use Python 3 with assertions enabled.

    python3 check.py
    python3 -B check_strong.py
    python3 -B check_slice.py
    shasum -a 256 -c SHA256SUMS

The check uses rational matrices for the endpoint coefficients, Haar second-moment identities on a matching finite group, the four insertion prefixes, and small-field examples of both same-color derivative remainders. Midpoint integration of the spatial kernel in dimension three is a floating-point illustration. These finite checks supplement the mathematical argument. The numerical output is in check.log. The second script verifies the orientation of the rotated input in (C4), the signed path derivatives in (C5)–(C7), the same-color quadratic cancellation in (B7), and the rational exponents in (C2) and (D4). See check_strong.log. A third script checks the Fock commutator on test monomials, path counting and square variations from the slice argument. See check_slice.log.

To rebuild the PDF locally, run python3 typeset.py with pdfLaTeX installed. A rebuild can change PDF metadata and the file checksum. The proof in Sections 1–6 first yields a weaker exponent. Supplements A–E then give the stated large-coupling estimates.

## AI trajectory

- Chronological sanitized trace: [trace/session_trace.jsonl](trace/session_trace.jsonl) (86 UTC events across 4 sessions)
- Overview: [AI_TRAJECTORY.md](AI_TRAJECTORY.md)
