# Pairwise agreement and directional reversals — verification supplement, v3

Use Python 3.10 or later, standard library only, without optimization. Unpack the archive, change into its directory and run:

```text
python3 -B verify.py
python3 -B calculator.py 859 707 769 738 756 747 824
```

The first command ends with `PASS` or raises an exception. The second returns percentages for the continuous rule, so multiply aligned percentages by 859/100 to recover the SN1 count interval 0 to 13. No solver, downloads, waveform data, time-ordered stages or model weights are needed.

## What is checked

- `verify.py` checks the ten-row parity example, a three-row rounding example, 564 split-specific histogram pairs, 61 repeated-night cases plus SN1, the cross-input overlap and the original and symmetric outcomes. `historical.py` checks rational primal and dual certificates for the historical relaxation and both sets of published stage panels. `calculator.py` and `facets.py` derive the six-total probability rule and check its input domain. This is not a test of trial membership, exposure to suggestions, clock synchronization or predictive accuracy.
- `counts.csv` contains 171 primary and 171 matched-input rows. Keys group a recoded cluster, session and physician pair; pair order here is always ascending. All rows use the same eligible gaps for the two input settings. The analytical weight of a row is 1/(20 × number of eligible nights in its cluster × 3). DX = AX − BX and DY = AY − BY. A strict reversal has DX × DY < 0. If DX < 0 < DY, exchange X with Y, including AX with AY, BX with BY and U with V. R always uses the original order. All numbers are on the original denominator. Do not use row order as the original bootstrap sampling order.
- `decisions.csv` is the 61-case condensed trail, linked to `certificates.json`. The positive initial leads are a and b. For aligned count G the ordered residuals are a − G and G − b. Compare G with the smaller lead t to test original direction; equality at either lead gives a tie. The two rational bounds are not necessarily integer endpoints.
- For each case, `certificates.json` stores six **oriented** 5 × 5 matrices in AB, AX, AY, BX, BY, XY order. Cells are row major with the first stream as row. Stages 0–4 denote W, N1, N2, N3 and REM. A witness maps a four-stage string in ABXY order to its frequency; omitted cells are zero. Its six projections must equal all 150 entries. Sparse dual weights use zero-based flattened indices. Each minimum certificate bounds the aligned indicator from below; each maximum certificate bounds its negative from below. All 625 assignments are checked exactly. The integer witnesses attain the inward-rounded limits. The `twins` are equality patterns for the **totals only**, not stage tables.
- `trios.csv` omits reader IDs. Columns ending in `pattern_counts` contain counts in the order 0000, 0001, 0010, 0011, 0012, 0100, 0101, 0102, 0110, 0111, 0112, 0120, 0121, 0122, 0123. Pattern digits are equality blocks, not named stages. The seventh count is U. Each pair preserves its row's N and six agreements only.
- `choo.json` uses original matrix row,column keys: A = automatic, E2 = external manual, R = local review, E1 = local manual. Four-digit strings use A,E2,R,E1. For the added panels only, `omit:` denotes an excluded expert-wake agreement. `svetnik.json` keeps the source order manual, full A review, partial A review, A, partial B review, B; raw percent agreement is the upper triangle divided by ten. Common-core bounds are conditional on the stated assumptions.

## Expected checks and limits

SN1: t = 9; matrix endpoints 8 and 12; observed 12. Repeated nights: 29 excluded, one guaranteed, 31 ambiguous; original/opposite/common winner/tie = 5/24/30/2; participant-weighted reversal mean 36.1111%. Historical exact u is 17.00%–20.15%. Choo's endpoints are 789/7,101 and 1,717/5,931 under the additional shared-subset interpretation. The split-specific paired checks sum to 564. These checks start from recoded summaries and stored observations. They do not independently regenerate the observations, the five-way third-reader alternatives, the full Dreem analysis, or signal inference. Certificates apply separately, not simultaneously across targets.

## Provenance

See the article and supplement for analysis windows, model versions and the distinction between planned and exploratory work. Source publications: Svetnik et al., Table 1, doi:10.1093/sleep/30.11.1562; Choo et al., Figures 1–2, doi:10.3389/fneur.2023.1123935 (CC BY, numerical tables transcribed and reoriented). PSG-IPA v1.0.0 by D. Alvarez-Estevez, PhysioNet, doi:10.13026/esx0-nw71, CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/): voting, matching, aggregation and alternative integer tables by this analysis. Repeated nights: Ying et al., NEMAR nm001124 v1.0.1, doi:10.82901/nemar.nm001124 (CC0-1.0), originally doi:10.17605/OSF.IO/GX36M. The constructed alternatives are not patient records. No source endorses this analysis. Recoding does not guarantee anonymity of sparse summaries. Do not attempt record linkage.
