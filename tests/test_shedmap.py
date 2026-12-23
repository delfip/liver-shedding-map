from pathlib import Path

import numpy as np
import pytest
from streamlit.testing.v1 import AppTest

from shedmap import GENES, Tissue, bootstrap_interval, estimate, simulate_plasma
from shedmap.genes import blood_profile, liver_profiles

APP = str(Path(__file__).parent.parent / "app.py")


@pytest.fixture(scope="module")
def tissue():
    return Tissue()


def plasma(tissue, death, seed=0, **changes):
    settings = {"liver_share": 0.2, "depth": 200_000, "distortion": 0} | changes
    return simulate_plasma(tissue, death, rng=np.random.default_rng(seed), **settings)


def test_profiles_sum_to_one():
    assert np.allclose(liver_profiles([0, 0.3, 1]).sum(axis=1), 1)
    assert blood_profile().sum() == pytest.approx(1)


def test_genes_peak_in_the_documented_zone(tissue):
    profiles = tissue.zone_profiles()
    expected = {"CYP2E1": 0, "CYP1A2": 0, "GLUL": 0, "HAMP": 1, "IGFBP2": 1,
                "HAL": 2, "SDS": 2, "PCK1": 2}
    for gene, zone in expected.items():
        assert profiles[:, GENES.index(gene)].argmax() == zone


def test_positions_run_from_vein_to_corner(tissue):
    assert 0 <= tissue.position.min() < 0.1
    assert 0.9 < tissue.position.max() <= 1
    assert (tissue.zone_sizes > 0).all()
    # The spot closest to a central vein must be central.
    distance = np.linalg.norm(tissue.xy - tissue.veins[0], axis=1)
    assert tissue.zone[distance.argmin()] == 0


@pytest.mark.parametrize("death", [[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1], [80, 20, 5]])
def test_pattern_is_recovered_from_a_good_sample(tissue, death):
    result = estimate(tissue, plasma(tissue, death))
    assert np.allclose(result.zone_share, np.array(death) / sum(death), atol=0.06)
    assert result.liver_share == pytest.approx(0.2, abs=0.01)


def test_same_seed_gives_same_sample(tissue):
    first = plasma(tissue, [1, 2, 3], seed=5, distortion=0.3)
    assert (first == plasma(tissue, [1, 2, 3], seed=5, distortion=0.3)).all()
    assert (first != plasma(tissue, [1, 2, 3], seed=6, distortion=0.3)).any()
    assert first.sum() == 200_000


def test_fewer_counts_give_a_wider_interval(tissue):
    widths = []
    for depth in (2_000, 200_000):
        counts = plasma(tissue, [3, 2, 1], depth=depth)
        low, high = bootstrap_interval(tissue, counts, np.random.default_rng(0))
        assert (low <= high).all()
        widths.append((high - low).mean())
    assert widths[0] > 2 * widths[1]


def test_no_cell_death_gives_only_blood_and_no_estimate(tissue):
    counts = plasma(tissue, [0, 0, 0])
    assert counts[blood_profile() == 0].sum() == 0
    with pytest.raises(ValueError, match="no liver RNA"):
        estimate(tissue, counts)


@pytest.mark.parametrize("death", [[1, 2], [-1, 0, 0], [np.nan, 0, 0]])
def test_bad_death_values_are_rejected(tissue, death):
    with pytest.raises(ValueError):
        plasma(tissue, death)


def test_app_starts_and_reacts():
    app = AppTest.from_file(APP, default_timeout=60).run()
    assert not app.exception
    app.selectbox(key="pattern").select("Portal").run()
    assert not app.exception
    assert app.slider(key="portal").value > app.slider(key="central").value


def test_app_shows_a_larger_error_for_a_poor_sample():
    def shown_error(app):
        assert not app.exception
        text = next(m.value for m in app.markdown if m.value.startswith("Average error"))
        return float(text.split("**")[1].split()[0])

    app = AppTest.from_file(APP, default_timeout=60).run()
    good = shown_error(app)
    app.slider(key="liver_percent").set_value(1)
    app.select_slider(key="depth").set_value(1_000)
    app.run()
    assert good < 5 < shown_error(app)


def test_app_explains_when_nothing_is_dying():
    app = AppTest.from_file(APP, default_timeout=60).run()
    for zone in ("central", "mid", "portal"):
        app.slider(key=zone).set_value(0)
    app.run()
    assert not app.exception
    assert "No cells are dying" in app.info[0].value
