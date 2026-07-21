"""ZF: a fused multiview coordinate for amino acids.

Three descriptor views (surface electrostatics, molecular geometry, hydration
structure) are fused by similarity network fusion; the coordinate ZF is the first
non-trivial eigenvector of the random-walk Laplacian of the fused network.
"""
from ZF.fusion import (
    VIEW_WEIGHTS,
    K_NEIGHBOURS,
    fuse,
    build_view_kernels,
    detect_views,
    fiedler,
    laplacian_spectrum,
    eigengap_profile,
)
from ZF.pipeline import compute_zf, load_descriptors

__version__ = "1.0.0"

__all__ = [
    "VIEW_WEIGHTS",
    "K_NEIGHBOURS",
    "fuse",
    "build_view_kernels",
    "detect_views",
    "fiedler",
    "laplacian_spectrum",
    "eigengap_profile",
    "compute_zf",
    "load_descriptors",
    "__version__",
]
