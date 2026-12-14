# Quality control of the A17 T2T v6.0 gene set

All reviews used the same three steps as the v5 table: reviewer, independent skeptic (re-checks every row), judge for disagreements (`docs/review/T2T_GUIDELINES.md`). Rates are given with Wilson 95 % intervals.

- **coding-status error**: the verified call moves the gene between `protein_coding` and any other class, i.e. into or out of the filtered GFF;
- **class error**: any difference in `gene_class`;
- **description error**: for genes that are protein-coding after review, the description changed materially (<50 % informative-term overlap).

## 1. Stratified QA sample (used to tune the rules)

| Stratum (genes) | Reviewed | Coding-status errors before tuning | after tuning | Class errors before | after | Description errors |
|---|---:|---:|---:|---:|---:|---:|
| gene_fragment (1365) | 39 | 1 (3%; 0%–13%) | 1 (3%; 0%–13%) | 11 (28%; 17%–44%) | 11 (28%; 17%–44%) | 0 (0%; 0%–9%) |
| lncRNA_candidate (732) | 40 | 7 (18%; 9%–32%) | 3 (8%; 3%–20%) | 11 (28%; 16%–43%) | 7 (18%; 9%–32%) | 0 (0%; 0%–9%) |
| partial_model (371) | 15 | 2 (13%; 4%–38%) | 2 (13%; 4%–38%) | 4 (27%; 11%–52%) | 4 (27%; 11%–52%) | 0 (0%; 0%–20%) |
| protein_coding/merged (v5 split fixed) (1301) | 29 | 0 (0%; 0%–12%) | 0 (0%; 0%–12%) | 0 (0%; 0%–12%) | 0 (0%; 0%–12%) | 1 (3%; 1%–17%) |
| protein_coding/modified (2745) | 29 | 5 (17%; 8%–35%) | 3 (10%; 4%–26%) | 5 (17%; 8%–35%) | 3 (10%; 4%–26%) | 4 (14%; 5%–31%) |
| protein_coding/new (3669) | 29 | 20 (69%; 51%–83%) | 7 (24%; 12%–42%) | 20 (69%; 51%–83%) | 17 (59%; 41%–74%) | 3 (10%; 4%–26%) |
| protein_coding/rebuilt (147) | 22 | 3 (14%; 5%–33%) | 3 (14%; 5%–33%) | 3 (14%; 5%–33%) | 3 (14%; 5%–33%) | 2 (9%; 3%–28%) |
| protein_coding/same (27719) | 40 | 3 (8%; 3%–20%) | 4 (10%; 4%–23%) | 3 (8%; 3%–20%) | 4 (10%; 4%–23%) | 2 (5%; 1%–17%) |
| protein_coding/v5 model (lifted) (1622) | 30 | 18 (60%; 42%–75%) | 4 (13%; 5%–30%) | 18 (60%; 42%–75%) | 6 (20%; 10%–37%) | 0 (0%; 0%–11%) |
| pseudogene (2353) | 38 | 4 (11%; 4%–24%) | 4 (11%; 4%–24%) | 9 (24%; 13%–39%) | 7 (18%; 9%–33%) | 0 (0%; 0%–9%) |
| readthrough (281) | 26 | 8 (31%; 17%–50%) | 3 (12%; 4%–29%) | 12 (46%; 29%–65%) | 5 (19%; 9%–38%) | 0 (0%; 0%–13%) |
| transposable_element (1850) | 30 | 0 (0%; 0%–11%) | 0 (0%; 0%–11%) | 0 (0%; 0%–11%) | 0 (0%; 0%–11%) | 0 (0%; 0%–11%) |
| unsupported_orf (12725) | 48 | 0 (0%; 0%–7%) | 1 (2%; 0%–11%) | 3 (6%; 2%–17%) | 8 (17%; 9%–30%) | 0 (0%; 0%–7%) |

Weighted over the 56880 classified genes of the sampling frame: coding-status error ~11.6% before tuning, ~8.5% after tuning (optimistic: tuned on this sample); description error ~3.9%.

## 2. Validation of the tuned rules (fresh sample, reviewed after tuning)

Genes whose class changed when the rules were tuned, sampled at random by type of change and reviewed blind (the card shows only the tuned call).

| Change (genes) | Reviewed | Tuned call confirmed (coding status) | Tuned class confirmed | Expected wrong coding status | Confirmed after the post-validation fixes |
|---|---:|---:|---:|---:|---:|
| non-coding->protein_coding (284) | 30 | 17 (57%; 39%–73%) | 17 (57%; 39%–73%) | ~123 | 24 (80%; 63%–90%) |
| protein_coding->gene_fragment (2942) | 40 | 38 (95%; 83%–99%) | 24 (60%; 45%–74%) | ~147 | 38 (95%; 83%–99%) |
| protein_coding->pseudogene (367) | 25 | 24 (96%; 80%–99%) | 23 (92%; 75%–98%) | ~15 | 24 (96%; 80%–99%) |
| protein_coding->transposable_element (418) | 25 | 25 (100%; 87%–100%) | 25 (100%; 87%–100%) | ~0 | 25 (100%; 87%–100%) |
| protein_coding->unsupported_orf (307) | 25 | 19 (76%; 57%–89%) | 6 (24%; 11%–43%) | ~74 | 19 (76%; 57%–89%) |

About 359 of the 4318 genes whose class the tuning changed are expected to have the wrong coding status (unbiased estimate, from the calls as reviewed). Two rule defects found in this sample were then fixed (fragment identity threshold back to 35 %; the lncRNA-candidate paralog exception now requires a v5 gene at another locus); the last column is therefore optimistic.

## 3a. Recomputed TF calls (changed, merged, rebuilt or new models)

- Genes reviewed: 521; pipeline call accepted: 327 (63%)
- Class changed: 81; TF call changed: 78; TF family changed: 5
- Verification: verified: upheld by independent skeptic 498; contested: resolved by judge (skeptic) 23

## 3b. TF genes moved out of protein_coding (DAP-seq exclusions)

- Genes reviewed: 238; pipeline call accepted: 199 (84%)
- Class changed: 32; TF call changed: 5; TF family changed: 0
- Verification: verified: upheld by independent skeptic 234; contested: resolved by judge (skeptic) 2; contested: resolved by judge (new call) 1; contested: resolved by judge (reviewer A) 1

## 3c. TF genes moved out of protein_coding by the tuned rules (DAP-seq exclusions)

- Genes reviewed: 132; pipeline call accepted: 70 (53%)
- Class changed: 59; TF call changed: 25; TF family changed: 0
- Verification: verified: upheld by independent skeptic 125; contested: resolved by judge (skeptic) 6; contested: resolved by judge (reviewer A) 1

## 3d. TF genes moved out of protein_coding by the post-validation fixes (DAP-seq exclusions)

- Genes reviewed: 5; pipeline call accepted: 1 (20%)
- Class changed: 4; TF call changed: 1; TF family changed: 0
- Verification: verified: upheld by independent skeptic 5

