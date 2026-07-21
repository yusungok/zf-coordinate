"""Command-line entry points.

Each subcommand imports its own module inside the handler rather than at module
scope, so a subcommand needing only the base install does not pull in torch or
rdkit on behalf of one that does.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

DEFAULT_DATA = Path(__file__).resolve().parents[1] / "data"
DEFAULT_OUT = Path("results")


def _coordinate(args):
    from ZF import pipeline

    embeddings = np.load(Path(args.data) / "view_b/embeddings.npy")
    df = pipeline.load_descriptors(args.data, embeddings=embeddings)
    result = pipeline.compute_zf(df)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    result["zf"].rename("ZF").rename_axis("aa_key").to_frame().to_csv(
        out / "zf_coordinate.csv", lineterminator="\n"
    )
    (out / "spectrum.json").write_text(
        json.dumps(
            {
                "eigenvalues": result["spectrum"].tolist(),
                "eigengaps": result["eigengaps"],
                "diffusion_iterations": result["iterations"],
                "sign_anchor_rho": result["anchor_rho"],
            },
            indent=2,
        ),
        encoding="utf-8",
        newline="\n",
    )
    print(f"wrote {out / 'zf_coordinate.csv'}")
    print(f"converged after {result['iterations']} iterations")
    print("leading eigengaps: " + ", ".join(f"{g:.4f}" for g in result["eigengaps"][:3]))


def _observables(args):
    from ZF import analysis

    result = analysis.run(
        args.data, args.out, n_bootstrap=args.bootstrap, n_permutation=args.permutation
    )
    for name, entry in result["observables"].items():
        lo, hi = entry["ci95"]
        print(
            f"{name}: n={entry['n']} rho={entry['spearman']:+.4f} "
            f"95% CI [{lo:+.3f}, {hi:+.3f}] p={entry['permutation_p']:.4f}"
        )
        print(
            "  size-controlled: "
            + ", ".join(f"{k} {v:+.4f}" for k, v in entry["partial"].items())
        )


def _surface(args):
    from ZF import surface

    table = surface.build_patch_table(args.data)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    table.to_csv(out / "surface_patch.csv", index=False, lineterminator="\n")
    print(f"wrote {out / 'surface_patch.csv'} ({len(table)} residues)")


def _view_a(args):
    from ZF import view_a

    table = view_a.build(args.data)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    table.to_csv(out / "view_a.csv", lineterminator="\n")
    print(f"wrote {out / 'view_a.csv'} ({table.shape[1]} columns)")


def _view_b(args):
    from ZF import view_b
    from ZF.graphs import load_graph_cache

    graphs = load_graph_cache(Path(args.data) / "view_b/graphs")
    keys = sorted(graphs)
    history = []
    embeddings = view_b.train(graphs, keys, seed=args.seed, history=history)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    np.save(out / f"embeddings_seed{args.seed}.npy", embeddings)
    pd.DataFrame({"epoch": range(1, len(history) + 1), "loss": history}).to_csv(
        out / f"training_loss_seed{args.seed}.csv", index=False, lineterminator="\n"
    )
    live = int((embeddings.std(axis=0) > view_b.VARIANCE_FLOOR).sum())
    print(f"seed {args.seed}: {live}/{embeddings.shape[1]} dimensions above the variance floor")


def _robustness(args):
    from ZF import robustness

    result = robustness.run(args.data, args.out, mode=args.mode)
    loo = result["leave_one_out"]
    print(
        f"leave-one-out: n={loo['n_usable']} median={loo['median']:.4f} "
        f"p5={loo['p5']:.4f} min={loo['min']:.4f}"
    )
    if "subsample" in result:
        sub = result["subsample"]
        print(
            f"subsample (m={sub['size']}): n={sub['n_usable']} median={sub['median']:.4f} "
            f"p5={sub['p5']:.4f} min={sub['min']:.4f}"
        )


def build_parser():
    """Construct the argument parser.

    Returns
    -------
    argparse.ArgumentParser
    """
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("--data", default=str(DEFAULT_DATA), help="package data directory")
    common.add_argument("--out", default=str(DEFAULT_OUT), help="output directory")

    parser = argparse.ArgumentParser(
        prog="zf", parents=[common], description="ZF coordinate pipeline"
    )
    sub = parser.add_subparsers(dest="command", required=True)

    sub.add_parser(
        "coordinate", parents=[common], help="compute ZF from the shipped descriptors"
    ).set_defaults(func=_coordinate)

    observables = sub.add_parser(
        "observables", parents=[common], help="correlate ZF with the observables"
    )
    observables.add_argument("--bootstrap", type=int, default=10000)
    observables.add_argument("--permutation", type=int, default=10000)
    observables.set_defaults(func=_observables)

    sub.add_parser(
        "surface", parents=[common], help="regenerate patch descriptors from surface points"
    ).set_defaults(func=_surface)

    sub.add_parser(
        "view-a", parents=[common], help="rebuild the View A descriptor table"
    ).set_defaults(func=_view_a)

    view_b_parser = sub.add_parser(
        "view-b", parents=[common], help="retrain the geometric encoder"
    )
    view_b_parser.add_argument("--seed", type=int, default=1000)
    view_b_parser.set_defaults(func=_view_b)

    robustness = sub.add_parser(
        "robustness", parents=[common], help="stability under residue resampling"
    )
    robustness.add_argument("--mode", choices=["quick", "full"], default="quick")
    robustness.set_defaults(func=_robustness)

    return parser


def main(argv=None):
    """Parse arguments and dispatch.

    Returns
    -------
    int
        Process exit status.
    """
    args = build_parser().parse_args(argv)
    args.func(args)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
