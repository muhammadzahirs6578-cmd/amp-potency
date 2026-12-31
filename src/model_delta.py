"""The Δ-model: one shared ESM-2 encoder, two peptides, one predicted change.

Both peptides go through the SAME encoder object. Their pooled vectors are
joined as [h_a, h_b, h_a - h_b]. The difference term is the engine of the
project: anything the two peptides share cancels to roughly zero there, so the
head cannot answer from peptide family and has to use the substitution.
"""
import esm
import torch
import torch.nn as nn

ENCODER_NAME = "esm2_t12_35M_UR50D"


def masked_mean(reps, toks, alphabet):
    """Average the residue vectors, ignoring padding, start and end tokens."""
    keep = ((toks != alphabet.padding_idx)
            & (toks != alphabet.cls_idx)
            & (toks != alphabet.eos_idx)).unsqueeze(-1).to(reps.dtype)
    return (reps * keep).sum(1) / keep.sum(1).clamp(min=1)


def load_encoder(n_frozen_layers=8):
    """Load ESM-2 35M and freeze the embedding plus the lowest layers."""
    encoder, alphabet = getattr(esm.pretrained, ENCODER_NAME)()
    for p in encoder.embed_tokens.parameters():
        p.requires_grad = False
    for layer in encoder.layers[:n_frozen_layers]:
        for p in layer.parameters():
            p.requires_grad = False
    for p in encoder.lm_head.parameters():
        p.requires_grad = False
    if hasattr(encoder, "contact_head"):
        for p in encoder.contact_head.parameters():
            p.requires_grad = False
    return encoder, alphabet


class DeltaModel(nn.Module):
    def __init__(self, n_frozen_layers=8, hidden=256, dropout=0.1):
        super().__init__()
        self.encoder, self.alphabet = load_encoder(n_frozen_layers)
        self.repr_layer = self.encoder.num_layers
        dim = self.encoder.embed_dim
        self.head = nn.Sequential(
            nn.Linear(dim * 3, hidden), nn.ReLU(),
            nn.Dropout(dropout), nn.Linear(hidden, 1),
        )

    def embed(self, toks):
        out = self.encoder(toks, repr_layers=[self.repr_layer])
        return masked_mean(out["representations"][self.repr_layer], toks, self.alphabet)

    def forward(self, toks_a, toks_b):
        h_a, h_b = self.embed(toks_a), self.embed(toks_b)
        joined = torch.cat([h_a, h_b, h_a - h_b], dim=-1)
        return self.head(joined).squeeze(-1)
