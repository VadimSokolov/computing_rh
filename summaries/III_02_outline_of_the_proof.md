# Chapter III.2. Outline of the proof

<!-- cite:begin -->
From *Computing the Riemann Hypothesis, Volume III: Chebyshev, Landau and Thorin: Our Version of the Proof of the Riemann Hypothesis for Dirichlet L Functions* by Nicholas G. Polson and Vadim Sokolov (2026), chapter 2. Cite as Polson and Sokolov (2026), *Computing the Riemann Hypothesis, Volume III: Chebyshev, Landau and Thorin: Our Version of the Proof of the Riemann Hypothesis for Dirichlet L Functions*, edition 2, https://doi.org/10.5281/zenodo.24813361. Book page: https://vsokolov.org/books/computing_rh/. Source: https://github.com/VadimSokolov/computing_rh.
<!-- cite:end -->

How does the book prove the Riemann Hypothesis (RH) and the generalised Riemann Hypothesis (GRH) for Dirichlet L functions, and what exactly is claimed? The chapter outlines the proof of Alpöge and Claude, which is formally verified in Lean 4 and not refereed, in the shortened form of the readable Lean edition of Sernau. It states the theorem that L(s, chi) is nonzero for Re s above one half, for every Dirichlet character, and writes the argument in ten steps. The analytic half takes the prime remainder, its transform with signed residues, Landau's theorem for simple real poles, a prime chosen after the hypothetical zero, and a criterion that turns a one sided bound for the remainder into a zero free half plane. The arithmetic half measures a lattice of automorphic forms on a unitary group through a chain of theta lifts by covolume and index: Theorem A (short integral forms), Theorem B (few translates span) and Theorem C (integral forms are long), whose comparison gives the main inequality. The book proves these deductions in prose from eleven inputs quoted from the Lean edition and matched to its declarations, with a table of inputs and a ledger of the status of every step. The one sided constant 128 phi(q_0)+18 for real arguments is proved in the book from the integer bound of the edition. The half plane Re s > 7/8 is a theorem of OpenAI and is not what is proved here. The chapter states what not to claim: the proof is conditional on the inputs and is not an independent proof.

## From the literature

The theorem of Alpöge and Claude with its Lean formalisation (Alpöge 2026; Lean FRO and Mathlib Initiative 2026), the readable Lean edition (Sernau 2026), the outline of the shortened proof (Rubinstein 2026), the zero free half plane Re s > 7/8 with its formal proof (OpenAI 2026), Landau's theorem on Laplace transforms of nonnegative functions (Landau 1905), the zero density method for a prime in a class (Heath-Brown), the theorem of Siegel and Walfisz on primes in progressions (see Davenport), Behrend's construction of sets without arithmetic progressions (Behrend 1946), and the Stepanov method of auxiliary polynomials.

## New results

<!-- results:begin -->
- [The Riemann hypothesis and GRH for Dirichlet L functions, the book's account of the formally verified proof](../RESULTS.md#riemann_hypothesis_and_grh_for_dirichlet_l_functions_alpoge_and_claude_assembled) (Volume III, Theorem 2.1.1, page 7; conditional on Theorems A and B and Inputs R, S, L and X of the edition, formally verified in Lean, not refereed): The theorem of Alpoge and Claude, that RH and GRH for Dirichlet L functions hold, is formally verified in Lean 4 and not refereed; the section gives the book's account of the chain, with the criterion of Proposition mq:prop:family proved in the book and Theorems A and B and the four inputs of Theorem C taken from the edition. New in this book.
<!-- results:end -->

## Key terms

Riemann Hypothesis, RH, generalised Riemann Hypothesis, GRH, Dirichlet L function, Alpöge and Claude, Lean 4, formal verification, Sernau edition, eleven inputs, prime remainder, Landau theorem, signed residues, Levy measure, Thorin measure, main inequality, Theorem A, Theorem B, Theorem C, theta lifts, automorphic forms on a unitary group, covolume, index, Stepanov method, comparison, zero free half plane, conditional proof, not refereed
