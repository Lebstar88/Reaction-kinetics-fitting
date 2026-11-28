import numpy as np
import pandas as pd

from src import analyse, config, generate_data


def test_integrated_rate_laws_at_t0():
    for func in (analyse.zero_order, analyse.first_order, analyse.second_order):
        assert np.isclose(func(0.0, 0.5, 0.01), 0.5)


def test_half_life_formulas():
    c0 = 0.5
    k1 = 0.02
    assert np.isclose(analyse.first_order(analyse.half_life("first", k1, c0), c0, k1), c0 / 2)
    k2 = 0.3
    assert np.isclose(analyse.second_order(analyse.half_life("second", k2, c0), c0, k2), c0 / 2)
    k0 = 0.001
    assert np.isclose(analyse.zero_order(analyse.half_life("zero", k0, c0), c0, k0), c0 / 2)


def test_first_order_is_selected():
    res = analyse.analyse(generate_data.generate())
    assert res["best"] == "first"
    assert res["models"].loc[0, "delta_aicc"] == 0


def test_rate_constants_recovered():
    df = generate_data.generate()
    rates = analyse.rate_constants(df, "first")
    for row in rates.itertuples():
        assert abs(row.k - generate_data.true_k(row.temperature_K)) / generate_data.true_k(row.temperature_K) < 0.05


def test_activation_energy_recovered():
    res = analyse.analyse(generate_data.generate())
    arr = res["arrhenius"]
    assert abs(arr["ea_kj"] - config.TRUE_EA / 1000) < 3
    assert arr["r2"] > 0.99


def test_k_increases_with_temperature():
    res = analyse.analyse(generate_data.generate())
    assert res["rates"].k.is_monotonic_increasing


def test_predict_k_matches_arrhenius():
    res = analyse.analyse(generate_data.generate())
    arr = res["arrhenius"]
    k = analyse.predict_k(arr, 308.15)
    assert abs(k - generate_data.true_k(308.15)) / generate_data.true_k(308.15) < 0.1
