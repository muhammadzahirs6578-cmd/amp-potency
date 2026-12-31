"""One shared place that reads config/seeds.yaml and seeds every random source.

Phase 2 read the seed and never used it. Phase 3 shuffles data and initialises
network weights, so the seed finally has a job to do.
"""
import os
import random

import yaml

SEEDS_PATH = "config/seeds.yaml"


def get_seed(path=SEEDS_PATH):
    """Return the single project seed from config/seeds.yaml."""
    with open(path, encoding="utf-8") as f:
        return int(yaml.safe_load(f)["seed"])


def set_seed(seed=None, quiet=False):
    """Seed Python, NumPy and PyTorch from config/seeds.yaml. Returns the seed."""
    if seed is None:
        seed = get_seed()
    random.seed(seed)
    os.environ["PYTHONHASHSEED"] = str(seed)
    try:
        import numpy as np
        np.random.seed(seed)
    except ImportError:
        pass
    try:
        import torch
        torch.manual_seed(seed)
        torch.cuda.manual_seed_all(seed)
    except ImportError:
        pass
    if not quiet:
        print(f"seed set to {seed} (from {SEEDS_PATH})")
    return seed
