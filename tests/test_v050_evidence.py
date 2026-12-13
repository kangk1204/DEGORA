"""Regression cases for the evidence eligibility and provenance rules."""

import numpy as np
import pandas as pd
import pytest

from degora.aggregate import collapse_gene_source_units
from degora.harmonize import TableMapping, harmonize_frame
from degora.reanalysis import derive_welch_deg
from degora.score_db import degora_score_table, study_gene_evidence


def _table(study, unit, **changes):
    rows = pd.DataFrame(
        {"gene": ["X", "Y", "Z"], "fc": [2.0, -1.0, 0.3], "p": [0.001, 0.02, 0.4]}
    )
    return harmonize_frame(
        rows,
        TableMapping("gene", "fc", "p"),
        dict(
            study_id=study,
            source_unit_id=unit,
            species="Human",
            source_input_type="author_deg_table",
            table_scope="full_results",
            n_ctrl=3,
            n_treat=3,
            **changes,
        ),
    )


@pytest.mark.parametrize("role", ["count_matrix", "estimated_count_matrix"])
@pytest.mark.parametrize("empty", [["C1"], ["T2"], ["C1", "C2", "C3"]])
def test_invalid_library_stops_before_testing(tmp_path, role, empty):
    control, treatment = ["C1", "C2", "C3"], ["T1", "T2", "T3"]
    df = pd.DataFrame({"gene": [f"G{i}" for i in range(20)]})
    for name in control + treatment:
        df[name] = 0 if name in empty else np.arange(20) * 10
    df.to_csv(tmp_path / "counts.csv", index=False)
    out = tmp_path / "out.csv"
    with pytest.raises(ValueError, match="library") as exc:
        derive_welch_deg(
            tmp_path / "counts.csv",
            out,
            role=role,
            gene_column="gene",
            control_samples=control,
            treatment_samples=treatment,
        )
    assert all(name in str(exc.value) for name in empty)
    assert not out.exists()


@pytest.mark.parametrize("lfc,p", [(0.0, 0.05), (2.0, 1.0)])
def test_finite_legacy_neutral_does_not_replicate(lfc, p):
    x = pd.concat([_table("A", "A"), _table("B", "B")], ignore_index=True)
    x.loc[x.study_id.eq("B") & x.gene_symbol.eq("X"), ["lfc", "pvalue", "signed_z"]] = [
        lfc,
        p,
        0.0,
    ]
    before = x.copy()
    scores, ev, meta = degora_score_table(x, min_studies=2)
    for f in [ev, study_gene_evidence(x), collapse_gene_source_units(x)]:
        assert f.loc[f.gene_symbol.eq("X"), "source_unit_id"].tolist() == ["A"]
    assert set(scores.gene_symbol) == {"Y", "Z"}
    assert meta["n_legacy_neutral_rows_excluded"] == 1
    assert meta["evidence_policy_version"]
    pd.testing.assert_frame_equal(before, x)


def test_inconsistent_sign_rejected_at_boundary():
    h = _table("A", "A")
    h.loc[h.gene_symbol.eq("X"), "signed_z"] = -3.0
    with pytest.raises(ValueError, match="opposite"):
        degora_score_table(h, min_studies=1)


def test_distinct_species_cannot_create_support():
    h = pd.concat([_table("A", "A"), _table("B", "B")], ignore_index=True)
    h.loc[h.study_id.eq("B"), "species"] = "Homo sapiens"
    assert len(degora_score_table(h)[0]) == 3
    h.loc[h.study_id.eq("B"), "species"] = "Mus musculus"
    for operation in [
        degora_score_table,
        collapse_gene_source_units,
        study_gene_evidence,
    ]:
        with pytest.raises(ValueError, match="species"):
            operation(h)


@pytest.mark.parametrize("order", [[3.0, -3.0], [-3.0, 3.0]])
@pytest.mark.parametrize("adj", [None, 0.001])
def test_opposite_top_ties_require_resolution(order, adj):
    df = pd.DataFrame(
        {
            "gene": ["X", "X", "X", "Y"],
            "fc": [*order, 1.0, 1.0],
            "p": [1e-5, 1e-5, 0.01, 0.03],
            "q": [adj, adj, 0.01, 0.04],
        }
    )
    with pytest.raises(ValueError, match=r"opposite.*X"):
        harmonize_frame(df, TableMapping("gene", "fc", "p", "q"), {"study_id": "A"})


def test_nonwinning_ties_and_identical_copies_are_permitted():
    df = pd.DataFrame(
        {"gene": ["X"] * 4, "fc": [1.0, 1.0, 2.0, -2.0], "p": [0.001, 0.001, 0.1, 0.1]}
    )
    out = harmonize_frame(df, TableMapping("gene", "fc", "p"), {"study_id": "A"})
    assert out.lfc.tolist() == [1.0]


def test_only_contributing_sources_and_pipelines_are_attributed():
    a = _table("A", "U", pipeline="first", source_url="https://example.org/a")
    c = _table("C", "U", pipeline="second", source_url="https://example.org/c")
    e = study_gene_evidence(
        pd.concat([a, c.loc[c.gene_symbol.ne("X")]], ignore_index=True)
    ).set_index("gene_symbol")
    assert e.loc["X", "contributing_pipelines"] == "first"
    assert e.loc["X", "source_url"] == "https://example.org/a"
    assert e.loc["Y", "contributing_pipelines"] == "first;second"
    assert (
        e.loc["Y", "contributing_source_urls"]
        == "https://example.org/a;https://example.org/c"
    )


@pytest.mark.parametrize("a,b", [((3, None), (None, 3)), ((3, 3), (None, None))])
def test_missing_counts_are_not_combined(a, b):
    h = pd.concat(
        [
            _table("A", "U").assign(n_ctrl=a[0], n_treat=a[1]),
            _table("B", "U").assign(n_ctrl=b[0], n_treat=b[1]),
        ],
        ignore_index=True,
    )
    e = study_gene_evidence(h)
    assert e[["n_ctrl", "n_treat"]].isna().all().all()
    assert e.source_quality_weight.eq(0.75).all()


def test_two_complete_pairs_do_not_produce_a_third_pair():
    h = pd.concat(
        [
            _table("A", "U").assign(n_ctrl=3, n_treat=8),
            _table("B", "U").assign(n_ctrl=5, n_treat=2),
        ],
        ignore_index=True,
    )
    e = study_gene_evidence(h)
    assert set(zip(e.n_ctrl, e.n_treat)) == {(5, 2)}
