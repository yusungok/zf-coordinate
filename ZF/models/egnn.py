"""E(n)-equivariant graph neural network encoder.

Messages depend on interatomic distance only, so node features are invariant and
coordinate updates equivariant under rotation and translation. A molecule
embedding is read out by pooling node features through a projection head.
"""
from __future__ import annotations

from typing import Dict, List, Optional, Tuple

import torch
import torch.nn as nn
import torch.nn.functional as F


class EGNNLayer(nn.Module):
    """One message-passing layer with a coordinate and a feature update.

    Parameters
    ----------
    hidden_dim : int
        Width of the node feature and message representations.
    """

    def __init__(self, hidden_dim: int):
        super().__init__()
        self.phi_e = nn.Sequential(
            nn.Linear(hidden_dim * 2 + 1, hidden_dim), nn.SiLU(),
            nn.Dropout(p=0.1),
            nn.Linear(hidden_dim, hidden_dim), nn.SiLU(),
            nn.Dropout(p=0.1),
        )
        self.phi_x = nn.Linear(hidden_dim, 1, bias=False)
        self.phi_h = nn.Sequential(
            nn.Linear(hidden_dim + hidden_dim, hidden_dim), nn.SiLU(),
            nn.Dropout(p=0.1),
            nn.Linear(hidden_dim, hidden_dim),
        )
        self.norm_h = nn.LayerNorm(hidden_dim)

    @torch.no_grad()
    def _norm2(self, t: torch.Tensor, dim: int = -1) -> torch.Tensor:
        return torch.linalg.vector_norm(t, dim=dim)

    def forward(
        self,
        h: torch.Tensor,
        x: torch.Tensor,
        edge_index: torch.Tensor,
        record_internal: bool = False,
        recorder: Optional[Dict[str, List[torch.Tensor]]] = None,
    ) -> Tuple[torch.Tensor, torch.Tensor]:
        """Update node features and coordinates.

        Parameters
        ----------
        h : Tensor of shape (n_atoms, hidden_dim)
        x : Tensor of shape (n_atoms, 3)
        edge_index : Tensor of shape (2, n_edges)
        record_internal : bool
            Append per-layer message and displacement norms to recorder.
        recorder : dict, optional
            Collects the keys 'm_norm' and 'dx_norm'.

        Returns
        -------
        (Tensor, Tensor)
            Updated features and coordinates.
        """
        src, dst = edge_index
        x_i, x_j = x[src], x[dst]
        h_i, h_j = h[src], h[dst]

        d2 = (x_i - x_j).pow(2).sum(-1, keepdim=True)
        m_ij = self.phi_e(torch.cat([h_i, h_j, d2], dim=-1))

        rel = x_i - x_j
        dist = (rel.pow(2).sum(-1, keepdim=True) + 1e-8).sqrt()
        trans = self.phi_x(m_ij) * (rel / dist)

        dx = torch.zeros_like(x)
        dx.index_add_(0, src, trans)
        x = x + dx

        agg = torch.zeros_like(h)
        agg.index_add_(0, src, m_ij)
        h = self.norm_h(h + self.phi_h(torch.cat([h, agg], dim=-1)))

        if record_internal and recorder is not None:
            recorder.setdefault("m_norm", []).append(self._norm2(m_ij, dim=-1).detach().cpu())
            recorder.setdefault("dx_norm", []).append(self._norm2(dx, dim=-1).detach().cpu())

        return h, x


class EGNNEncoder(nn.Module):
    """Stack of EGNN layers with a pooled, projected molecule embedding.

    Parameters
    ----------
    z_embed_dim : int
        Width of the atomic-number embedding.
    hidden_dim : int
        Node feature width.
    num_layers : int
        Number of message-passing layers.
    out_dim : int
        Embedding dimension.
    readout : {'mean', 'max'}
        Pooling over atoms.
    """

    def __init__(
        self,
        z_embed_dim: int = 128,
        hidden_dim: int = 128,
        num_layers: int = 5,
        out_dim: int = 256,
        readout: str = "mean",
    ):
        super().__init__()
        if readout not in {"mean", "max"}:
            raise ValueError(f"readout must be 'mean' or 'max', got {readout!r}")
        self.readout = readout
        self.z_emb = nn.Embedding(100, z_embed_dim)
        self.h0 = nn.Linear(z_embed_dim, hidden_dim)
        self.layers = nn.ModuleList([EGNNLayer(hidden_dim) for _ in range(num_layers)])
        self.proj = nn.Sequential(
            nn.Linear(hidden_dim, hidden_dim),
            nn.LayerNorm(hidden_dim),
            nn.SiLU(),
            nn.Linear(hidden_dim, out_dim),
        )

    def forward(
        self,
        z: torch.Tensor,
        pos: torch.Tensor,
        edge_index: torch.Tensor,
        record_internal: bool = False,
        recorder: Optional[Dict[str, List[torch.Tensor]]] = None,
    ) -> torch.Tensor:
        """Encode one molecule.

        Parameters
        ----------
        z : Tensor of shape (n_atoms,)
            Atomic numbers.
        pos : Tensor of shape (n_atoms, 3)
        edge_index : Tensor of shape (2, n_edges)
        record_internal : bool
        recorder : dict, optional

        Returns
        -------
        Tensor of shape (out_dim,)
            L2-normalized embedding.
        """
        h = self.h0(self.z_emb(z))
        x = pos
        for layer in self.layers:
            h, x = layer(h, x, edge_index, record_internal=record_internal, recorder=recorder)
        mol = h.mean(dim=0) if self.readout == "mean" else h.max(dim=0).values
        return F.normalize(self.proj(mol), dim=-1)
