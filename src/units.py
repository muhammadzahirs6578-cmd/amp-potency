python
from Bio.SeqUtils.ProtParam import ProteinAnalysis


def mw(seq):
    """Molecular weight in g/mol, computed from the sequence.

    g/mol is the same as µg/µmol, which is what makes the conversion below work.
    This raises an error on non-standard residues (X, B, Z, U), so it must only
    run AFTER the canonical-amino-acid filter.
    """
    return ProteinAnalysis(seq).molecular_weight()


def ugml_to_uM(ugml, seq):
    """Convert a MIC in µg/ml to µM.

    (µg/ml) ÷ (µg/µmol) = µmol/ml = mmol/L, and × 1000 gives µmol/L = µM.
    """
    return ugml / mw(seq) * 100
