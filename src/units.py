from Bio.SeqUtils.ProtParam import ProteinAnalysis

STANDARD = set("ACDEFGHIKLMNPQRSTVWY")


def is_standard(seq):
    """True when the sequence uses only the 20 standard amino acid letters."""
    return bool(seq) and not set(seq.upper()) - STANDARD


def mw(seq):
    """Molecular weight in g/mol, computed from the sequence.

    g/mol is the same as ug/umol, which is what makes the conversion below work.
    Letters outside the standard 20 (X, B, Z, U) are rejected here with a clear
    message, so the error cannot be mistaken for a Biopython bug.
    """
    if not is_standard(seq):
        bad = sorted(set(seq.upper()) - STANDARD)
        raise ValueError(
            f"mw() needs the 20 standard amino acids; found {bad} in {seq!r}. "
            "Run the canonical-amino-acid filter before converting units."
        )
    return ProteinAnalysis(seq).molecular_weight()


def ugml_to_uM(ugml, seq):
    """Convert a MIC in ug/ml to uM.

    (ug/ml) / (ug/umol) = umol/ml = mmol/L, and x 1000 gives umol/L = uM.
    """
    return ugml / mw(seq) * 1000