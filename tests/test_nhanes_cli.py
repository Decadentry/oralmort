import json

import numpy as np
import pandas as pd

from oralmort.cli import main
from oralmort.nhanes import _merge_rare, add_missing_indicators, read_mortality


def test_read_mortality_fixed_width(tmp_path):
    lines = [
        "62161         10   ..                     93 92",
        "62162         2.   ..                     .  .",
        "62163         11008..                     40 39",
    ]
    p = tmp_path / "m.dat"
    p.write_text("\n".join(lines) + "\n")
    m = read_mortality(p)
    assert list(m.SEQN) == [62161, 62162, 62163]
    assert m.loc[0, "mortstat"] == 0 and m.loc[0, "permth_int"] == 93 and m.loc[0, "permth_exm"] == 92
    assert np.isnan(m.loc[1, "mortstat"])
    assert m.loc[2, "ucod_leading"] == 8 and m.loc[2, "mortstat"] == 1


def test_missing_indicators_and_rare_levels():
    d = pd.DataFrame({"cat": ["a"] * 20 + ["b"] * 15 + [None] * 3, "bin": [0.0] * 30 + [1.0] * 5 + [np.nan] * 3,
                      "num": list(range(37)) + [np.nan]})
    out, cov = add_missing_indicators(d, ["cat", "bin", "num"])
    assert set(out["cat"]) == {"a", "b"}  # 3 missing merged into the modal level
    assert set(out["bin"]) == {"no"}  # 'yes' (5) and 'missing' (3) are rare -> merged
    assert "num_missing" in cov and out["num"].isna().sum() == 0
    assert _merge_rare(pd.Series(["x"] * 12 + ["y"] * 12), 10).nunique() == 2


def test_cli_evalue(capsys):
    assert main(["evalue", "--hr", "0.77", "--lower", "0.68", "--upper", "0.87"]) == 0
    out = json.loads(capsys.readouterr().out)
    assert round(out["evalue_point"], 2) == 1.92


def test_cli_errors(capsys):
    assert main(["evalue", "--hr", "0.77", "--lower", "0.68"]) == 2
    assert main(["bias", "--hr", "0.8", "--rr-ud", "0.5", "--rr-eu", "2"]) == 2
    assert main(["power", "--n", "5", "--p-exposed", "0.5", "--p-moderator", "0.5", "--risk", "0.1", "--hr", "0.8",
                 "--ratio", "0.8"]) == 2
    assert main(["cohort", "--raw", "/nonexistent"]) == 2


def test_cli_bias_and_power(capsys):
    assert main(["bias", "--hr", "0.77", "--rr-ud", "2", "--rr-eu", "2"]) == 0
    out = json.loads(capsys.readouterr().out)
    assert out["most_conservative_adjusted"] > 0.77
    assert main(["power", "--n", "9676", "--p-exposed", "0.5", "--p-moderator", "0.5", "--risk", "0.108", "--hr", "0.8",
                 "--ratio", "0.8"]) == 0
    out = json.loads(capsys.readouterr().out)
    assert 0 < out["power"] < 1


def test_cli_extreme_inputs(capsys):
    assert main(["evalue", "--hr", "1e308", "--common"]) == 2
    assert main(["evalue", "--hr", "0.8", "--rr", "--common"]) == 2
    assert main(["power", "--n", "1000", "--p-exposed", "1e-300", "--p-moderator", "0.5", "--risk", "0.1", "--hr", "0.8",
                 "--ratio", "0.8"]) == 2
    assert main(["cohort", "--raw", "README.md"]) == 2


def test_cli_rejects_inf():
    import pytest

    with pytest.raises(SystemExit):
        main(["power", "--n", "100", "--p-exposed", "0.5", "--p-moderator", "0.5", "--risk", "0.1", "--hr", "inf", "--ratio", "0.8"])


def test_design_matrix_rejects_missing_categorical():
    import pytest

    from oralmort.ipw import design_matrix

    with pytest.raises(ValueError):
        design_matrix(pd.DataFrame({"c": ["a", "b", None]}), ["c"])
