"""Calibration provenance labels in the generated localisation score report."""
from wholecell.validate.loc_compare import _calibration_relation, _localisation_preset


def test_validation_calibration_relations():
    opencell = _calibration_relation("opencell", "jurkat")
    assert opencell["independent"] is False
    assert opencell["relation"] == "cross_assay_with_aggregate_calibration_reuse"
    assert "OpenCell and HPA-JURKAT" in opencell["detail"]

    hpa_holdout = _calibration_relation("hpa_jurkat_holdout_half", "jurkat")
    assert hpa_holdout["independent"] is False
    assert hpa_holdout["relation"] == "gene_disjoint_with_shared_background_calibration"
    assert "excluded from category-ratio calibration" in hpa_holdout["detail"]

    assert _calibration_relation("hpa_jurkat_fit_half", "jurkat")["relation"] == "calibration_fit_set"
    assert _calibration_relation("hpa_test_half", "jurkat")["independent"] is False
    assert _calibration_relation("hpa_consensus_all", "jurkat")["relation"] == "aggregate_reference_not_holdout"

    common_cfg = {"inventory": {"params": {"localisation": {"preset": "common"}}}}
    legacy_cfg = {"inventory": {"params": {"localisation": {"preset": "legacy_v7"}}}}
    assert _localisation_preset(common_cfg) == "common"
    assert _localisation_preset(legacy_cfg) == "legacy_v7"

    legacy = _calibration_relation("opencell", "jurkat", _localisation_preset(legacy_cfg))
    assert legacy["independent"] is None
    assert legacy["relation"] == "legacy_preset_relation_unassessed"
    assert "inactive" in legacy["detail"]


if __name__ == "__main__":
    test_validation_calibration_relations()
    print("ok test_validation_calibration_relations")
