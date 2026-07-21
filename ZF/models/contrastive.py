"""Contrastive objective and augmentations for the geometric encoder.

Two augmented copies of each molecule are encoded and matched against each other
with a normalized temperature-scaled cross-entropy loss; augmentations are a
random rotation, isotropic coordinate noise, and edge dropout. A variance term
penalizes embedding dimensions whose spread across the batch falls below one.
"""
from __future__ import annotations

import torch
import torch.nn as nn


def random_rotation_matrix(device=None, dtype=torch.float32) -> torch.Tensor:
    """Draw a uniformly distributed rotation matrix from SO(3).

    Parameters
    ----------
    device : torch.device, optional
    dtype : torch.dtype

    Returns
    -------
    Tensor of shape (3, 3)
    """
    a = torch.randn(3, 3, device=device, dtype=dtype)
    q, r = torch.linalg.qr(a)
    # QR of a Gaussian matrix draws from O(3); the sign product forces det = +1,
    # making the draw uniform on SO(3) rather than including reflections.
    return q * torch.sign(torch.diag(r)).prod()


def augment_views(
    pos: torch.Tensor, rot_aug: bool = True, noise_sigma: float = 0.02
) -> tuple[torch.Tensor, torch.Tensor]:
    """Produce two independently augmented coordinate sets.

    Parameters
    ----------
    pos : Tensor of shape (n_atoms, 3)
    rot_aug : bool
        Apply a random rotation.
    noise_sigma : float
        Standard deviation of the coordinate noise, in Angstrom.

    Returns
    -------
    (Tensor, Tensor)
    """

    def once() -> torch.Tensor:
        out = pos.clone()
        if rot_aug:
            out = out @ random_rotation_matrix(device=out.device, dtype=out.dtype).T
        if noise_sigma and noise_sigma > 0:
            out = out + torch.randn_like(out) * noise_sigma
        return out

    return once(), once()


def nt_xent_loss(z1: torch.Tensor, z2: torch.Tensor, temperature: float = 0.07) -> torch.Tensor:
    """Normalized temperature-scaled cross-entropy loss over a paired batch.

    Parameters
    ----------
    z1, z2 : Tensor of shape (batch, dim)
        Embeddings of the two augmented views, row-aligned.
    temperature : float

    Returns
    -------
    Tensor
        Scalar loss.
    """
    batch = z1.shape[0]
    z = torch.cat([z1, z2], dim=0)
    sim = (z @ z.T) / temperature
    sim.masked_fill_(torch.eye(2 * batch, dtype=torch.bool, device=z.device), -1e9)
    targets = torch.arange(batch, device=z.device)
    return nn.CrossEntropyLoss()(sim, torch.cat([targets + batch, targets], dim=0))


def edge_dropout(edge_index: torch.Tensor, drop: float = 0.1) -> torch.Tensor:
    """Randomly remove a fraction of edges.

    Parameters
    ----------
    edge_index : Tensor of shape (2, n_edges)
    drop : float
        Fraction to remove.

    Returns
    -------
    Tensor of shape (2, n_kept)
    """
    if drop <= 0 or edge_index.numel() == 0:
        return edge_index
    keep = torch.rand(edge_index.size(1), device=edge_index.device) > drop
    return edge_index[:, keep]


def variance_loss(z: torch.Tensor, eps: float = 1e-4) -> torch.Tensor:
    """Penalize embedding dimensions with across-batch standard deviation below one.

    Parameters
    ----------
    z : Tensor of shape (batch, dim)
    eps : float

    Returns
    -------
    Tensor
        Scalar penalty.
    """
    return torch.relu(1.0 - (z.std(dim=0) + eps)).mean()
