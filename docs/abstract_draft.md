Slot [N] raw measurements pulled before filtering: 60,205 - DBAASP 4,931 E. coli measurements from 2,217 peptide records, plus GRAMPA 51,345, plus EIPpred train 3,143, plus EIPpred val 786. Sources overlap, so this is not a unique-peptide count.


Slot [CLEANED] peptides after filtering: 9,737 unique peptides, keyed on sequence plus both termini, from 12,212 independent E. coli MIC measurements. All values are log10 of MIC in micromolar.

Slot [REPEATS] peptides with two or more independent measurements: 1,575. Median disagreement between repeats: 0.3010 log10 units, about a factor of two. This figure sets the noise ceiling in Phase 4.

Slot [PAIRS] pairs of peptides differing by one or two substitutions, same length and same termini, normalised BLOSUM62 similarity of at least 0.9: 2,246 unordered pairs, written as 4,492 rows because each pair appears in both directions. 1,382 differ by one substitution and 864 by two. The research plan's gate was 1,500 unordered pairs, so Phase 2 passed.

Still to fill in later phases: the model's rank correlation on the grouped split, and the rank correlation against the protegrin-1 mutational scan.