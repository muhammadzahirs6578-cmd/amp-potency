python
from units import mw, ugml_to_uM

# Magainin-2, one of your six atlas peptides.
MAGAININ2 = "GIGKFLHSAKKFGKAFVGEIMNS"

# Hand-check: 23 residues. Published molecular weight is about 2,467 g/mol.
w = mw(MAGAININ2)
assert 2400 < w < 2530, f"MW looks wrong: {w}"

# Hand-check: 8 µg/ml ÷ 2466.92 g/mol × 1000 = 3.24 µM
got = ugml_to_uM(8.0, MAGAININ2)
assert abs(got - 3.243) < 0.05, f"8 µg/ml should be about 3.24 µM, got {got}"

# Doubling the concentration must double the µM value.
assert abs(ugml_to_uM(16.0, MAGAININ2) - 2 * got) < 1e-9

print(f"units.py OK — magainin-2 MW {w:.1f} g/mol, 8 µg/ml = {got:.3f} µM")
