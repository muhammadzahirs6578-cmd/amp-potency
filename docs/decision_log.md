date | decision | reason | alternative rejected
2026-12-29 | Drop GRAMPA rows with non-empty or unparseable modification field | avoids deciding while watching pair count | keep ambiguous rows
2026-12-29 | Target is log10 of MIC in µM | one comparable scale across sources | raw MIC
2026-12-29 | Pool all E. coli strains, keep strain column, list as limitation | stratifying shrinks data below pair gate | stratify by strain
2026-12-30 | Keep N/C termini as columns; drop only modified or non-standard residues; pairs must share identical termini | amidation is common and dropping it would cut the pair count | drop all terminus-modified peptides
2026-12-30 | DBAASP: use the activity field as MIC in µg/ml | verified on 4,571 E. coli entries - activity exactly equals the upper bound of concentration for µg/ml rows, 100% match, and equals upper bound x MW / 1000 for µM rows, median ratio 1.001 | parsing the concentration range string per unit
2026-12-30 | Inherit DBAASP upper-bound convention for MICs reported as a range | DBAASP already resolved ranges this way; we use their number rather than re-deriving one | taking the midpoint or lower bound of the range
2026-12-30 | Drop the 208 DBAASP E. coli entries that have no unit | cannot confirm what unit they are in; 4% of measurements, and repeat-measured peptides stay above 1,000 | keep them and assume µg/ml
