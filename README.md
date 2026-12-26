# Expanding the Twin-Prime Leak Cut from c < 1/6 to c < 1/4 via Graham–Selberg L^2-Interpolation and the Exact β < 1/2 Structural Barrier of Lichtman's Trace Expander

**Author:** Leonardo Arzeno ([ORCID 0009-0006-0536-4673](https://orcid.org/0009-0006-0536-4673))  
**Date:** December 25, 2026 (`v1.0.0`)  
**MSC 2020:** `Primary 11N36, 11N05; Secondary 11N37, 11P32`    
**Repository:** https://github.com/LeonardoArzeno/lichtman-leak-cut-1-4-beta-barrier  
**Zenodo DOI:** [10.5281/zenodo.25643589](https://doi.org/10.5281/zenodo.25643589) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25643589.svg)](https://doi.org/10.5281/zenodo.25643589)

## Overview

Establishes two unconditional results on Lichtman's minor-arc expander (arXiv:2611.28392) at shift 2: (1) An exact pointwise identity for |g_h(m)|^2 combined with Bombieri–Vinogradov (truncated at d <= (log A)^10) and Graham's Selberg-sieve diagonalization yields sum_{A<n<=2A} Lambda(n)|g_{h_N}(n+2)|^2 << A log Y, expanding the twin-prime leak bound V_{h_N}(N) = o(N) and the conditional implication EHL(c) => twin primes by +50% from c < 1/6 to c < 1/4 (proved sharp across all L^p Hölder exponents p >= 2). (2) A structural barrier theorem proving that Lichtman's trace-power + SL_2(Z/SZ) equidistribution engine is rigidly locked to beta < 1/2 (the multiplicity k cancels identically against the pigeonhole limit S <= x).

## Scope and Dependencies

Builds on Graham (1978), Bombieri–Vinogradov, Lichtman (arXiv:2611.28392), and our Lean-4 shift-2 formalization doi:10.5281/zenodo.25206945.

## Repository Contents & MD5 Checksums

| File | Size (bytes) | MD5 |
|---|---:|---|
| `paper/Artigo4_Lichtman_Leak_Cut_1_4_and_Beta_Barrier.pdf` | 460,985 | `E882F61B8B1E5E0AA2F618FEB634C955` |
| `paper/Artigo4_Lichtman_Leak_Cut_1_4_and_Beta_Barrier.tex` | 18,082 | `FD82ACD093FB3C75DA0386C19A4107FA` |
| `scripts/verify_lichtman_c_1_4.py` | 5,268 | `2F64550EBE72B323EEBD681C2B468820` |

## Reproducing Verification & PDF

```bash
python scripts/verify_lichtman_c_1_4.py
pdflatex -interaction=nonstopmode paper/Artigo4_Lichtman_Leak_Cut_1_4_and_Beta_Barrier.tex
pdflatex -interaction=nonstopmode paper/Artigo4_Lichtman_Leak_Cut_1_4_and_Beta_Barrier.tex
```

## License

Preprint and accompanying documentation are released under **CC BY 4.0**; verification scripts are released under **MIT**.
