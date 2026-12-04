# The Latin Tableau Conjecture for at most five distinct row lengths

Peiwei Wu and Qian Peng · Version 1.0.0 · 4 December 2026

[Read the manuscript (PDF)](latin-tableau-five-lengths.pdf) · [LaTeX source](latin-tableau-five-lengths.tex) · [Versioned release `v1.0.0`](https://github.com/zxcipo753/latin-tableau-five-lengths/releases/tag/v1.0.0)

## Overview

We prove the **Latin Tableau Conjecture** of Chow and Tiefenbruck (*Electron. J. Combin.* 32(2), 2025, `doi:10.37236/13248`, `arXiv:2408.04086`) in full generality for **every Ferrers diagram with at most five distinct positive row lengths**, with no restriction on row multiplicities, board dimensions, or number of colors.

We also determine the exact combinatorial boundary of multi-layer integral lifting on the triangular group-block graph $G_r = \{(i,j) : 1 \le i,j \le r,\; i+j \le r+1\}$: every nonnegative real stack on $G_r$ with integer layer margins and integer edge totals lifts integrally **if and only if $r \le 5$** (for every $r \ge 6$, $G_r$ contains a $3 \times 4$ rectangle admitting Vlach's six-layer half-integral obstruction).

## Main components

1. **Rank-ticket equivalence and common-quota geometry (`staircase_prices.py`, `staircase_subdivisions.py`):** reduces both real and integral proper colorings for any $r$ distinct row lengths to Minkowski-sum membership in $\binom{r-1}{2}$ northwest free coordinates $K$, and coarsens the common normal fan of the $43$ matching polytopes $Q_{IJ}$ for $r = 5$ from $6{,}046$ cycle directions down to $136$ directed price rays in $82$ transpose classes (and $12$ directed rays for $r = 4$, giving an immediate closed-form proof for $r = 4$).
2. **Exact five-length real feasibility archive (`five-polarized-certificates.json.gz`, `five_polarized_prices.py`, `five_cone_volume.py`):** establishes all $136$ price inequalities ($82$ transpose classes) over the full $10$-dimensional nonnegative orthant using polarized vertex-cover bilinear forms, cumulative level-budget sharing, and acyclic matching-price transfers across $10{,}299$ base chambers, $11{,}227$ leaves, and $1{,}512{,}439$ exact integer/rational quadratic checks, independently audited to exact normalized simplex volume $1$ over $130{,}435$ simplices and $852$ wall-split equalities.
3. **Exact $13$-edge integral lifting (`five_integer_lift.cpp`):** exhausts all $2{,}168{,}673$ independent cycle sets ($1 \le k \le 6$) of the reduced $13$-edge bipartite graph $G'_5$, extracts all $51{,}280$ nonzero modular points and $75{,}938$ fractional residual vertices ($109$ layer-margin types), and constructs and independently checks an exact integral lift for every case.
4. **Lean 4.33.1 formal support (`FerrersPolarizedSupport.lean`):** formally verifies `cumulative_clip`, `polarized_le`, and `price_transfer` under standard axioms only.

## Reproducing all verifications

```bash
# 1. Verify certificate archive SHA-256
shasum -a 256 five-polarized-certificates.json.gz
# Expected: 8a961feb9968556dc57d91fb1c1f5f534030bdde4ed2c8e11db4adc27bec4790

# 2. Replay all 82 transpose classes (136 directed rays, 10,299 chambers, 11,227 leaves, 1,512,439 quadratic checks)
python3 five_polarized_prices.py check five-polarized-certificates.json.gz

# 3. Independent normalized-volume completeness audit (all 82 classes, 130,435 simplices, 852 wall equalities)
python3 five_cone_volume.py --all-prices --certificate five-polarized-certificates.json.gz --jobs 4

# 4. Exact 13-edge integral lifting across all 75,938 fractional residual vertices
c++ -O3 -std=c++17 five_integer_lift.cpp -o /tmp/check-five-lift
/tmp/check-five-lift

# 5. Lean 4.33.1 formal proof check of polarized & transfer lemmas
lean FerrersPolarizedSupport.lean
```

## Author contributions and use of AI

Peiwei Wu and Qian Peng conceived the project following their earlier three-length and bounded four-length study (`doi:10.5281/zenodo.24767107`), formulated the strategy separating five-length real feasibility from multi-layer integral lifting, directed the progression from rank-ticket flows and normal-fan coarsening to polarized vertex-cover certificates, cumulative sharing, acyclic price transfers, and the $G_5$/$G_6$ lifting dichotomy, reviewed the mathematical arguments, and take full responsibility for the paper. Under the authors' direction, OpenAI Codex derived the common-quota, normal-fan, polarized-cone, and modular cycle-basis proofs, built the certificate archive, implemented the Python and C++ verifiers, and wrote the Lean 4.33.1 supporting proofs; Google Gemini independently re-ran the polarized-certificate replay, normalized-volume audit, $75{,}938$-case C++ lifting verifier, and Lean 4.33.1 kernel check, verified the external bibliography, designed Figure 1, and assisted with manuscript preparation and typesetting.

Correspondence: Qian Peng, `qianpeng@student.unimelb.edu.au`. Code is distributed under the [MIT License](LICENSE); the manuscript and data archive are distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
