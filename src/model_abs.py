"""Baseline 4.1: the same ESM-2 encoder with an absolute log-MIC head.

This is the obvious alternative the project has to beat. It predicts one
peptide's potency on its own. At evaluation a pair's change is worked out as
pred(b) - pred(a), so it answers the same question a different way.
"""
import torch.nn as nn

from model_delta import load_encoder, masked_mean


class AbsModel(nn.Module):
    def __init__(self, n_frozen_layers=8, hidden=256, dropout=0.1):
        super().__init__()
        self.encoder, self.alphabet = load_encoder(n_frozen_layers)
        self.repr_layer = self.encoder.num_layers
        dim = self.encoder.embed_dim
        self.head = nn.Sequential(
            nn.Linear(dim, hidden), nn.ReLU(),
            nn.Dropout(dropout), nn.Linear(hidden, 1),
        )

    def embed(self, toks):
        out = self.encoder(toks, repr_layers=[self.repr_layer])
        return masked_mean(out["representations"][self.repr_layer], toks, self.alphabet)

    def forward(self, toks):
        return self.head(self.embed(toks)).squeeze(-1)

    def delta(self, toks_a, toks_b):
        """The change in log10 MIC, as the difference of two absolute guesses."""
        return self.forward(toks_b) - self.forward(toks_a)
