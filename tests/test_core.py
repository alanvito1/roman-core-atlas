import numpy as np
import pytest
import baseline_detect as bd
import completeness as cp
import planet_search as ps
import spatial_stats as ss

W, H = 1000, 800


def test_pspl_limits():
    assert ps.pspl_mag(np.array([1e4]), 0, 0.1, 10)[0] == pytest.approx(1.0, abs=1e-6)
    assert ps.pspl_mag(np.array([0.0]), 0, 0.1, 10)[0] > 9  # A(u=0.1) ~ 10.04
    assert ps.pspl_mag(np.array([0.0]), 0, 1.0, 10)[0] == pytest.approx(1.342, abs=1e-3)


def test_planet_search_finds_strong_anomaly_and_no_false_alarm():
    rng = np.random.default_rng(5)
    assert ps.search(*ps.synth(rng, True, amp_frac=0.2))["candidates"]
    assert not ps.search(*ps.synth(rng, False))["candidates"]


def test_clark_evans_poisson_regular_clustered():
    rng = np.random.default_rng(0)
    pois = ss.poisson(3000, W, H, rng)
    assert ss.clark_evans(pois, W, H, 10, rng)[3] == pytest.approx(1.0, abs=0.05)
    gx, gy = np.meshgrid(np.linspace(10, W - 10, 55), np.linspace(10, H - 10, 55))
    grid = np.column_stack([gx.ravel(), gy.ravel()]) + rng.normal(0, 1, (55 * 55, 2))
    assert ss.clark_evans(grid, W, H, 10, rng)[3] > 1.5
    cen = ss.poisson(60, W, H, rng)
    clus = np.vstack([c + rng.normal(0, 8, (50, 2)) for c in cen])
    assert ss.clark_evans(clus, W, H, 10, rng)[3] < 0.5


def test_pair_correlation_zero_for_poisson_positive_for_clusters():
    rng = np.random.default_rng(1)
    bins = np.geomspace(5, 200, 12)
    assert abs(ss.pair_corr(ss.poisson(4000, W, H, rng), W, H, rng, bins)[3:9]).max() < 0.15
    cen = ss.poisson(80, W, H, rng)
    clus = np.vstack([c + rng.normal(0, 10, (40, 2)) for c in cen])
    assert ss.pair_corr(clus, W, H, rng, bins)[:5].mean() > 1.0


def test_mst_regular_has_smaller_scatter_than_poisson():
    rng = np.random.default_rng(2)
    gx, gy = np.meshgrid(np.linspace(0, W, 40), np.linspace(0, H, 40))
    grid = np.column_stack([gx.ravel(), gy.ravel()]) + rng.normal(0, 1, (1600, 2))
    assert ss.mst_stats(grid)[1] < ss.mst_stats(ss.poisson(1600, W, H, rng))[1]


def test_tile_anomaly_detects_planted_overdensity():
    rng = np.random.default_rng(3)
    xy = np.vstack([ss.poisson(8000, W, H, rng), rng.normal([500, 400], 15, (400, 2))])
    _, _, _, an = ss.tile_anomalies(xy, W, H, 50)
    assert len(an) and abs(an.iloc[0]["x"] - 500) <= 75 and abs(an.iloc[0]["y"] - 400) <= 75


def test_inject_adds_peak_and_clips():
    g = np.full((60, 60), 100.0, np.float32)
    out = cp.inject(g, [(30.0, 30.0)], 50.0)
    assert out[30, 30] == pytest.approx(150.0, abs=0.5)
    assert out.max() <= 255 and cp.inject(g, [(30.0, 30.0)], 500.0).max() == 255.0


def test_detector_recovers_isolated_stars():
    rng = np.random.default_rng(4)
    g = np.full((400, 400), 50.0, np.float32) + rng.normal(0, 3, (400, 400)).astype(np.float32)
    pts = np.array([(x, y) for x in range(40, 380, 60) for y in range(40, 380, 60)], float)
    g = cp.inject(g, pts, 120.0)
    det, _, _ = bd.detect(g, np.ones_like(g, bool), 5.0, [3.0])
    assert cp.match_frac(det[["x_centroid", "y_centroid"]].to_numpy(), pts, 2.0) >= 0.9
    assert len(det) < 1.2 * len(pts)  # sem enxurrada de falsos positivos
