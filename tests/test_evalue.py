import math

import pytest

from oralmort.evalue import bias_adjusted, bounding_factor, evalue_estimate, evalue_rr, hr_to_rr


def test_evalue_known_values():
    # VanderWeele & Ding 2017: RR 3.9 -> E-value 7.26
    assert evalue_rr(3.9) == pytest.approx(7.26, abs=0.01)
    # protective ratios are inverted
    assert evalue_rr(0.5) == pytest.approx(evalue_rr(2.0))
    assert evalue_rr(1.0) == 1.0


def test_paper_hrs_rare_outcome():
    ev = evalue_estimate(0.77, 0.68, 0.87, rare=True)
    assert ev.evalue_point == pytest.approx(1.92, abs=0.01)
    assert ev.evalue_ci == pytest.approx(1.56, abs=0.01)
    ev2 = evalue_estimate(0.89, 0.80, 0.99, rare=True)
    assert ev2.evalue_point == pytest.approx(1.50, abs=0.01)
    assert ev2.evalue_ci == pytest.approx(1.11, abs=0.01)


def test_common_outcome_conversion_shrinks_towards_null():
    rr = hr_to_rr(0.5, rare=False)
    assert 0.5 < rr < 1
    expected = (1 - 0.5 ** math.sqrt(0.5)) / (1 - 0.5 ** math.sqrt(2.0))
    assert rr == pytest.approx(expected)
    assert hr_to_rr(1.0, rare=False) == pytest.approx(1.0)


def test_ci_crossing_null_gives_one():
    ev = evalue_estimate(0.9, 0.7, 1.2)
    assert ev.evalue_ci == 1.0


def test_harmful_estimate_uses_lower_limit():
    ev = evalue_estimate(2.0, 1.5, 2.6)
    assert ev.rr_ci_limit == 1.5
    assert ev.evalue_ci == pytest.approx(evalue_rr(1.5))


def test_rr_kind_ignores_rare_flag():
    a = evalue_estimate(0.8, kind="rr", rare=False)
    assert a.rr == 0.8 and a.rare


@pytest.mark.parametrize("bad", [0, -1, float("nan"), float("inf")])
def test_invalid_inputs(bad):
    with pytest.raises(ValueError):
        evalue_estimate(bad)


def test_invalid_ci_order_and_kind():
    with pytest.raises(ValueError):
        evalue_estimate(0.8, 0.9, 1.1)
    with pytest.raises(ValueError):
        evalue_estimate(0.8, kind="or")


def test_bounding_factor_and_adjustment():
    assert bounding_factor(2, 2) == pytest.approx(4 / 3)
    assert bias_adjusted(0.77, 2, 2) == pytest.approx(0.77 * 4 / 3)
    assert bias_adjusted(2.0, 2, 2) == pytest.approx(2.0 * 3 / 4)
    # a confounder at the E-value explains the estimate away exactly
    e = evalue_rr(0.77)
    assert bias_adjusted(0.77, e, e) == pytest.approx(1.0)
    with pytest.raises(ValueError):
        bounding_factor(0.5, 2)
