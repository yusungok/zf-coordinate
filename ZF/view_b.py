"""View B: a learned embedding of molecular geometry.

The encoder is trained without labels: two augmented copies of each molecule are
pushed together and different molecules pushed apart. With 19 molecules the
objective is data-starved, so the result depends on initialization; the shipped
checkpoint fixes one training run, and a seed sweep is provided to measure the
spread.

Embedding dimensions whose variance across molecules falls below a threshold
carry no information and are dropped downstream. A run in which every dimension
falls below it has collapsed and yields no usable embedding.

torch is imported inside the functions that need it, not at module scope, so the
base install runs without it.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

from ZF.graphs import load_graph_cache
from ZF.models.contrastive import augment_views, edge_dropout, nt_xent_loss, variance_loss
from ZF.models.egnn import EGNNEncoder

PRODUCTION_SEED = 1000

ENCODER_CONFIG = {
    "z_embed_dim": 128,
    "hidden_dim": 128,
    "num_layers": 5,
    "out_dim": 256,
    "readout": "mean",
}

TRAINING_CONFIG = {
    "epochs": 100,
    "lr": 1e-3,
    "weight_decay": 1e-4,
    "temperature": 0.2,
    "noise_sigma": 0.02,
    "rot_aug": True,
    "grad_clip": 1.0,
    "edge_drop": 0.1,
}

VARIANCE_FLOOR = 1e-8


class CollapsedEmbedding(RuntimeError):
    """Raised when no embedding dimension varies across molecules."""


def train(graphs, keys, seed=PRODUCTION_SEED, config=None, training=None, history=None):
    """Train the encoder and return embeddings for the given molecules.

    Parameters
    ----------
    graphs : dict of {str: (Tensor, Tensor, Tensor)}
        Output of load_graph_cache.
    keys : sequence of str
        Molecule keys to train on, in output order.
    seed : int
        Seed for torch and numpy.
    config : dict, optional
        Encoder configuration; defaults to ENCODER_CONFIG.
    training : dict, optional
        Training configuration; defaults to TRAINING_CONFIG.
    history : list, optional
        Appended with the loss at each epoch.

    Returns
    -------
    ndarray of shape (n_molecules, out_dim)

    Raises
    ------
    CollapsedEmbedding
        If every dimension has variance at or below VARIANCE_FLOOR.
    """
    import torch

    config = config or ENCODER_CONFIG
    training = training or TRAINING_CONFIG

    torch.manual_seed(seed)
    np.random.seed(seed)
    model = EGNNEncoder(**config)
    optimizer = torch.optim.Adam(
        model.parameters(), lr=training["lr"], weight_decay=training["weight_decay"]
    )

    for _ in range(training["epochs"]):
        model.train()
        optimizer.zero_grad()
        first, second = [], []
        for key in keys:
            z, pos, edges = graphs[key]
            p1, p2 = augment_views(pos, training["rot_aug"], training["noise_sigma"])
            first.append(model(z, p1, edge_dropout(edges, training["edge_drop"])).reshape(1, -1))
            second.append(model(z, p2, edge_dropout(edges, training["edge_drop"])).reshape(1, -1))
        Z1, Z2 = torch.cat(first, 0), torch.cat(second, 0)
        loss = nt_xent_loss(Z1, Z2, training["temperature"]) + variance_loss(
            torch.cat([Z1, Z2], 0)
        )
        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), training["grad_clip"])
        optimizer.step()
        if history is not None:
            history.append(float(loss.detach()))

    embeddings = embed(model, graphs, keys)
    if (embeddings.std(axis=0) > VARIANCE_FLOOR).sum() == 0:
        raise CollapsedEmbedding(f"all {embeddings.shape[1]} dimensions below variance floor")
    return embeddings


def embed(model, graphs, keys):
    """Encode molecules with a trained model, without augmentation.

    Returns
    -------
    ndarray of shape (n_molecules, out_dim)
    """
    import torch

    model.eval()
    with torch.no_grad():
        return np.stack(
            [model(*graphs[key]).reshape(-1).numpy() for key in keys]
        )


def load_checkpoint(path, config=None):
    """Load the shipped encoder checkpoint.

    Parameters
    ----------
    path : path-like
    config : dict, optional
        Encoder configuration; defaults to ENCODER_CONFIG.

    Returns
    -------
    EGNNEncoder
        Model in evaluation mode.
    """
    import torch

    model = EGNNEncoder(**(config or ENCODER_CONFIG))
    model.load_state_dict(torch.load(Path(path), map_location="cpu"))
    model.eval()
    return model


def embed_from_checkpoint(data_dir, keys=None):
    """Encode the shipped graphs with the shipped checkpoint.

    Parameters
    ----------
    data_dir : path-like
    keys : sequence of str, optional
        Defaults to all cached graphs, sorted.

    Returns
    -------
    (list of str, ndarray of shape (n_molecules, out_dim))
    """
    data_dir = Path(data_dir)
    graphs = load_graph_cache(data_dir / "view_b/graphs")
    keys = list(keys) if keys is not None else sorted(graphs)
    model = load_checkpoint(data_dir / "view_b/egnn_checkpoint.pt")
    return keys, embed(model, graphs, keys)
