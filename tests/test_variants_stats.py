import math

import pytest

from ringside.stats import auroc, bootstrap_auroc
from ringside.variants import classify, mutate, snv_effect, translate

# ATG GCT TGT TAA = M A C *
CDS = "ATGGCTTGTTAA"


def test_translate():
    assert translate(CDS) == "MAC*"


def test_snv_missense():
    # c.4G>C: GCT -> CCT, Ala2Pro
    assert snv_effect("NM_X.1:c.4G>C", CDS) == (2, "A", "P")


def test_snv_synonymous_third_base():
    # c.6T>C: GCT -> GCC, still Ala
    assert snv_effect("NM_X.1:c.6T>C", CDS) == (2, "A", "A")


def test_snv_stop():
    # c.9T>A: TGT -> TGA, Cys3Ter
    assert snv_effect("NM_X.1:c.9T>A", CDS) == (3, "C", "*")


def test_snv_intronic_is_skipped():
    assert snv_effect("NM_X.1:c.6+3A>G", CDS) is None


def test_snv_reference_mismatch_raises():
    with pytest.raises(ValueError):
        snv_effect("NM_X.1:c.1C>A", CDS)


def test_classify_thresholds():
    assert classify(-2.0) == "LOF"
    assert classify(-1.0) == "INT"
    assert classify(0.0) == "FUNC"


def test_mutate_with_offset():
    assert mutate("ACDE", 11, "C", "W", offset=10) == "AWDE"
    with pytest.raises(ValueError):
        mutate("ACDE", 11, "A", "W", offset=10)


def test_auroc_basic():
    assert auroc([3, 4], [1, 2]) == 1.0
    assert auroc([1, 2], [3, 4]) == 0.0
    assert auroc([1], [1]) == 0.5
    assert math.isnan(auroc([], [1]))


def test_bootstrap_contains_point_estimate():
    a, lo, hi = bootstrap_auroc([1, 2, 3, 5], [0, 1, 2, 4], n_boot=200)
    assert lo <= a <= hi


def test_logistic_learns_separable_signal():
    import numpy as np
    from ringside.stats import fit_logistic

    rng = np.random.default_rng(0)
    x = rng.normal(size=(200, 2))
    y = (x[:, 0] > 0).astype(int)
    model = fit_logistic(x, y, l2=0.1)
    p = model(x)
    assert auroc(p[y == 1], p[y == 0]) > 0.98
    # the informative feature gets the big weight
    assert abs(model.weights[1]) > 5 * abs(model.weights[2])


def test_grouped_cv_keeps_groups_together():
    import numpy as np
    from ringside.stats import grouped_cv_predict

    rng = np.random.default_rng(1)
    x = rng.normal(size=(120, 1))
    y = (x[:, 0] + rng.normal(scale=0.5, size=120) > 0).astype(int)
    groups = np.repeat(np.arange(30), 4)
    p = grouped_cv_predict(x, y, groups, k=5)
    assert not np.isnan(p).any()
    assert auroc(p[y == 1], p[y == 0]) > 0.8
