# Data Card

## Sources
- DBAASP v3 (https://dbaasp.org) — License: Open-access data with attribution required (https://dbaasp.org/terms-and-conditions; paper CC BY-NC 4.0)
- GRAMPA (https://github.com/zswitten/Antimicrobial-Peptides) — License: No LICENSE file in repo (paper CC BY 4.0)
- EIPpred (https://doi.org/10.5281/zenodo.19876951) — License: GPL-3.0 (GitHub repo: https://github.com/NishaBajiya/EIPpred)

## Known limitations
- E. coli strains pooled; growth media not standardized


## Filters applied in Phase 2

Applied in this order by `src/clean_dbaasp.py`, `src/clean_grampa.py` and `src/clean_eippred.py`:

1. Species must be Escherichia coli, matched by exact name. A substring test on "coli" also matches Yersinia enterocolitica.
2. DBAASP only: the measurement type must be MIC.
3. The measurement must carry a unit.
4. The peptide must contain no unusual amino acids.
5. The sequence must use only the 20 standard amino acid letters.
6. Length must be between 5 and 50 residues.
7. The potency value must be a positive number.
8. GRAMPA only: the modification string must be one of four that name both termini exactly.

The standard-letter filter runs before any unit conversion, because `mw()` in
`src/units.py` rejects non-standard letters.

## Counts after Phase 2

| Stage | Rows |
| --- | --- |
| DBAASP E. coli measurements (true count, not 4,931) | 4,880 |
| DBAASP rows kept | 3,380 |
| GRAMPA E. coli rows | 9,150 |
| GRAMPA rows kept | 7,635 |
| EIPpred rows read | 3,929 |
| EIPpred rows kept | 3,884 |
| Measurements after removing 2,687 cross-source duplicates | 12,212 |
| Unique peptides, sequence plus termini | 9,737 |
| Peptides with known termini, eligible for pairing | 5,853 |
| Peptides measured two or more times | 1,575 |
| Unordered pairs | 2,246 |
| Pair rows, both directions | 4,492 |

Median disagreement between repeat measurements of the same peptide: 0.3010
log10 units, which is almost exactly a factor of two.

## Further limitations found in Phase 2

- EIPpred peptides carry no terminus information, so 3,884 peptides sit in `mic_clean.csv` but take no part in pairing.
- Growth medium is recorded for DBAASP rows only. GRAMPA and EIPpred do not supply it.
- Pairs are limited to peptides of equal length. Insertions and deletions are out of scope.