# Rigidity of complete sets of mutually unbiased bases from relative difference sets

A complete set of d+1 mutually unbiased bases (MUBs) in C^d is obtained from every (d,d,d,1) relative difference set (RDS) in an
abelian group. Such difference sets correspond to projective planes of order d with a certain abelian collineation group of order d².

- **Theorem 2.** For every d, such a complete set of MUBs is infinitesimally rigid. Up to equivalence it is an isolated point
  in the space of all complete sets of MUBs.
- **Theorem 4.** The d² vectors outside the standard basis form a toric 2-design. For d = 2 and d ≥ 7 they are rigid already as
  a 2-design; nearby 2-designs are translates and satisfy the MUB condition.
- **Theorem 5.** For d = 3, 4, 5 this fails. There are explicit continuous families of 2-designs through the MUBs. For d = 3 one is
  {(1, ω^j, α_j ω^l)} with ω = e^{2πi/3} and arbitrary |α_j| = 1; it joins the MUBs with a known counterexample to a conjecture of Zhu.

The results are a local form of Conjecture 4.9 of Iosue, Mooney, Ehrenberg and Gorshkov
([arXiv:2311.13479](https://arxiv.org/abs/2311.13479)), that the toric design of a complete set of MUBs must be a group.
Known before: uniqueness of complete sets for d ≤ 5 (Kostrikin and Tiep 1994, as reported by Boykin, Sitharam, Tiep and Wocjan,
[arXiv:quant-ph/0506089](https://arxiv.org/abs/quant-ph/0506089), Theorems 6.4 and 6.5; classification of all sets by Brierley, Weigert and Bengtsson),
uniqueness of complete sets with irreducible symmetry group for d ≠ 27 (ibid., Theorem 6.3), and isolation for prime d. We found no earlier result for the other prime powers in the literature
we searched; the search did not include MathSciNet, zbMATH, Google Scholar or the full text of the book of Kostrikin and Tiep
on orthogonal decompositions.
The word rigidity is used in a different sense by Nietert, Szilágyi and Weiner ([arXiv:1907.02469](https://arxiv.org/abs/1907.02469)) and
Matolcsi and Weiner ([arXiv:2112.00090](https://arxiv.org/abs/2112.00090)); they do not treat deformations.

The method is that of [equiangular-tight-frames-projective-planes](https://github.com/yudaikobayashi/equiangular-tight-frames-projective-planes),
where the same is proved for d²−d+1 equiangular vectors.

The proofs are by hand. This says nothing about the existence of complete sets of MUBs in dimension 6.

> Most derivations and programs were made by AI (Claude, Anthropic) under the author's direction. Not peer reviewed.

## Contents

- `paper/mub-rigidity.tex`, `.pdf` — the note.
- `code/check.py`, `check.out` — kernel dimensions for d ≤ 13 and a check of the families (NumPy).

## License

Text and paper: CC BY 4.0. Code: MIT (`code/LICENSE`). See `LICENSE`.
