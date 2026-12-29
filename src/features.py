from Bio.SeqUtils.ProtParam import ProteinAnalysis


def mw(seq):
    return ProteinAnalysis(seq).molecular_weight()


def ugml_to_uM(ugml, seq):
    return ugml / mw(seq) * 1000
