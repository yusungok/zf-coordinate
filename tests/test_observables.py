"""The reported observable correlations, regenerated.

Point estimates are deterministic and are asserted to 1e-3. Interval endpoints
and the permutation p-value depend on the resample count; these tests use a
reduced count for speed, and assert only that the intervals exclude zero. The
reported figures use the default count of 10000.
"""
from __future__ import annotations

import numpy as np
import pytest

from ZF import analysis, pipeline

EXPECTED_SPEARMAN = {
    "iri_mean_grain_size": 0.6078,
    "caco3_nucleation_time": 0.5104,
}

EXPECTED_PARTIAL_SASA = {
    "iri_mean_grain_size": 0.0635,
    "caco3_nucleation_time": 0.3858,
}

EXPECTED_SIZE_LOADING = {"sasa": -0.8912, "n_heavy": -0.7396}

EXPECTED_COMPARATORS_IRI = {
    "KD": -0.2542,
    "Volume_A3": -0.6722,
    "SASA_A2": -0.6533,
}


@pytest.fixture(scope="module")
def result(data_dir, tmp_path_factory):
    return analysis.run(
        data_dir,
        tmp_path_factory.mktemp("results"),
        n_bootstrap=200,
        n_permutation=200,
    )


@pytest.mark.parametrize("name,expected", EXPECTED_SPEARMAN.items())
def test_zero_order_correlation(result, name, expected):
    assert result["observables"][name]["spearman"] == pytest.approx(expected, abs=1e-3)


@pytest.mark.parametrize("name,expected", EXPECTED_PARTIAL_SASA.items())
def test_correlation_with_surface_area_controlled(result, name, expected):
    assert result["observables"][name]["partial"]["sasa"] == pytest.approx(expected, abs=1e-3)


@pytest.mark.parametrize("key,expected", EXPECTED_SIZE_LOADING.items())
def test_coordinate_size_loading(result, key, expected):
    assert result["coordinate_vs_size"][key] == pytest.approx(expected, abs=1e-3)


@pytest.mark.parametrize("scale,expected", EXPECTED_COMPARATORS_IRI.items())
def test_comparator_scales_on_iri(result, scale, expected):
    assert result["comparators"]["iri_mean_grain_size"][scale] == pytest.approx(expected, abs=1e-3)


def test_coordinate_beats_every_hydrophobicity_scale(result):
    for name, row in result["comparators"].items():
        for scale in ["KD", "WW", "HoppWoods", "Eisenberg"]:
            assert abs(row["ZF"]) > abs(row[scale]), f"{scale} on {name}"


def test_size_descriptors_outrank_the_coordinate_on_iri(result):
    row = result["comparators"]["iri_mean_grain_size"]
    assert abs(row["Volume_A3"]) > abs(row["ZF"])
    assert abs(row["SASA_A2"]) > abs(row["ZF"])


def test_intervals_exclude_zero(result):
    for name, entry in result["observables"].items():
        low, high = entry["ci95"]
        assert low > 0, f"{name} interval includes zero"
        assert high > low


def test_partial_correlation_matches_plain_correlation_without_controls():
    rng = np.random.default_rng(3)
    x, y = rng.normal(size=30), rng.normal(size=30)
    from scipy.stats import spearmanr

    assert pipeline.partial_spearman(x, y, []) == pytest.approx(
        spearmanr(x, y).statistic, abs=1e-9
    )


def test_molecular_size_matches_geometry(data_dir):
    size = pipeline.molecular_size(data_dir, ["GLY", "ALA", "TRP"])
    assert size.loc["GLY", "n_heavy"] == 5
    assert size.loc["ALA", "n_heavy"] == 6
    assert size.loc["TRP", "n_heavy"] == 15
    assert size.loc["GLY", "molecular_weight"] == pytest.approx(75.07, abs=0.02)
