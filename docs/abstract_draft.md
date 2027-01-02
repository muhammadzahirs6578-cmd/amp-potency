Slot [N] raw measurements pulled before filtering: 60,205 - DBAASP 4,931 E. coli measurements from 2,217 peptide records, plus GRAMPA 51,345, plus EIPpred train 3,143, plus EIPpred val 786. Sources overlap, so this is not a unique-peptide count.


Slot [CLEANED] peptides after filtering: 9,737 unique peptides, keyed on sequence plus both termini, from 12,212 independent E. coli MIC measurements. All values are log10 of MIC in micromolar.

Slot [REPEATS] peptides with two or more independent measurements: 1,575. Median disagreement between repeats: 0.3010 log10 units, about a factor of two. This figure sets the noise ceiling in Phase 4.

Slot [PAIRS] pairs of peptides differing by one or two substitutions, same length and same termini, normalised BLOSUM62 similarity of at least 0.9: 2,246 unordered pairs, written as 4,492 rows because each pair appears in both directions. 1,382 differ by one substitution and 864 by two. The research plan's gate was 1,500 unordered pairs, so Phase 2 passed.

Still to fill in later phases: the model's rank correlation on the grouped split, and the rank correlation against the protegrin-1 mutational scan.
Slot [SPLITS] how the pairs were divided: 2,246 pairs were split two ways and
both divisions were frozen to splits/split_manifest.json before any model was
written. The headline split groups peptides at 60% sequence identity into 278
clusters, merges any two clusters joined by a pair into 193 groups, and holds
out whole groups: 1,572 training, 337 validation and 337 test pairs sharing
zero peptides between training and testing. A random split of the same sizes
shares 356 peptides between training and testing, which is the leakage this
project was built to measure.

Slot [MODEL] what was trained: a shared-encoder model built on ESM-2
esm2_t12_35M_UR50D, 33,870,547 parameters of which 11,454,273 were trained and
22,416,274 frozen. Both peptides pass through the same encoder; their pooled
vectors are joined as [h_a, h_b, h_a - h_b] so that whatever the two peptides
share cancels out and the head has to use the substitution. An absolute-MIC
baseline sharing the same encoder was trained alongside it, on the same
peptides, so the two can be compared. The model learned antisymmetry without
being forced to: on 100 held-out pairs the mean of |f(a,b) + f(b,a)| is 0.0474
against a label spread of 0.5895.

Slot [LEAKAGE] how much the split choice matters: because every pair appears in
both directions, predicting no change for every pair is a well-defined floor.
Against that floor the delta-model cut validation error by 24.8% on the
grouped split (0.3558 against 0.4731) and by 66.4% on the random split (0.1028
against 0.3058). Same model, same settings, same amount of training data: a
random split made it look about 2.7 times more capable than an honest one.

Still to fill in Phase 4 and later: the model's rank correlation on the grouped
split test set, how the delta-model compares with the absolute baseline once the
baseline's predictions are subtracted, the measured noise ceiling, and the rank
correlation against the protegrin-1 mutational scan.
