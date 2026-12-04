# The Latin Tableau Conjecture for at most five distinct row lengths

Peiwei Wu and Qian Peng · Version 1.1.0 · 5 December 2026

[Manuscript (PDF)](latin-tableau-five-lengths.pdf) · [LaTeX source](latin-tableau-five-lengths.tex) · [Release `v1.1.0`](https://github.com/zxcipo753/latin-tableau-five-lengths/releases/tag/v1.1.0) · [Zenodo `v1.1.0` (`doi:10.5281/zenodo.24833810`)](https://doi.org/10.5281/zenodo.24833810) · [All versions (`doi:10.5281/zenodo.24833809`)](https://doi.org/10.5281/zenodo.24833809)

## Summary

We prove the Latin Tableau Conjecture of Chow and Tiefenbruck (*Electron. J. Combin.* 32(2), 2025, `doi:10.37236/13248`) for every finite Ferrers diagram with at most five distinct positive row lengths, without restriction on row multiplicities, board dimensions, or number of colors.

We also establish the sharp lifting dichotomy on the triangular group-block bipartite graph $G_r = \{(i,j) \in \{1,\dots,r\}^2 : i + j \le r + 1\}$: every nonnegative real stack on $G_r$ with integer layer margins and integer edge totals admits an integral lift with the same margins and edge totals if and only if $r \le 5$. For every $r \ge 6$, $G_r$ contains a $3 \times 4$ rectangle admitting Vlach's six-layer half-integral obstruction.

## Repository contents

1. **Manuscript (`latin-tableau-five-lengths.tex`, `latin-tableau-five-lengths.pdf`):** 13-page camera-ready manuscript (zero-warning build).
2. **Normal-fan reduction (`staircase_prices.py`, `staircase_subdivisions.py`):** coarsens the common normal fan of the $43$ matching polytopes $Q_{IJ}$ for $r = 5$ to $136$ directed price rays ($82$ transpose classes), and to $12$ rays ($8$ classes) for $r = 4$ (closed-form proof).
3. **Exact five-length fractional certificates (`five-polarized-certificates.json.gz`, `five_polarized_prices.py`, `five_cone_volume.py`):** proves all $82$ transpose classes over $\R_{\ge 0}^{10}$ across $10{,}299$ base chambers, $11{,}227$ leaves, and $1{,}512{,}439$ exact rational quadratic checks, audited to exact normalized simplex volume $1$ over $130{,}435$ simplices and $852$ wall-split equalities.
4. **Exact $13$-edge integral lifting (`five_integer_lift.cpp`):** exhausts all $2{,}168{,}673$ independent cycle sets ($1 \le k \le 6$) of the reduced core $G'_5$, extracting all $51{,}280$ nonzero modular points and lifting all $75{,}938$ fractional residual vertices ($109$ layer-margin types).
5. **Lean 4.33.1 formal support (`FerrersPolarizedSupport.lean`):** verifies `cumulative_clip`, `polarized_le`, and `price_transfer` under standard axioms only.

## Reproducing all verifications

```bash
# 1. Certificate archive integrity
shasum -a 256 five-polarized-certificates.json.gz
# Expected: 8a961feb9968556dc57d91fb1c1f5f534030bdde4ed2c8e11db4adc27bec4790

# 2. Polarized certificate replay (82 classes, 11,227 leaves, 1,512,439 checks)
python3 five_polarized_prices.py check five-polarized-certificates.json.gz

# 3. Independent normalized-volume audit (82 classes, 130,435 simplices)
python3 five_cone_volume.py --all-prices --certificate five-polarized-certificates.json.gz --jobs 4

# 4. Exact 13-edge integral lifting (75,938 residual vertices)
c++ -O3 -std=c++17 five_integer_lift.cpp -o /tmp/check-five-lift && /tmp/check-five-lift

# 5. Lean 4.33.1 formal check
lean FerrersPolarizedSupport.lean
```

## Author contributions and use of AI

Peiwei Wu and Qian Peng conceived the project as a continuation of their earlier three-length and bounded four-length study (`doi:10.5281/zenodo.24767107`), established the two-stage strategy separating five-length fractional feasibility from multi-layer integral lifting, directed the normal-fan, polarized-cone, and $G_5$/$G_6$ dichotomy developments, audited the proofs, and take full responsibility for the paper. Under the authors' direction, OpenAI Codex derived the algebraic reductions, built the certificate archive, implemented the Python and C++ verifiers, and wrote the Lean 4.33.1 lemmas; Google Gemini independently re-ran the certificate replay, normalized-volume audit, $75{,}938$-case lifting verifier, and Lean 4.33.1 check, verified the citations, designed Figure 1, and assisted with manuscript revision and typesetting.

Correspondence: Qian Peng (`qianpeng@student.unimelb.edu.au`). Code is distributed under the [MIT License](LICENSE); the manuscript and certificate archive are distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
