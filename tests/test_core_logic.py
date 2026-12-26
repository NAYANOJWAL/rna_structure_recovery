import math
from pathlib import Path
import sys

import pytest
import RNA

ROOT_DIR = Path(__file__).resolve().parent.parent
if str(ROOT_DIR) not in sys.path:
    sys.path.insert(0, str(ROOT_DIR))

from src.mutation_engine import apply_mutations
from src.recovery_methods import run_recovery
from src.rna_folding import compare_pairs, fold_ensemble, parse_pairs


METHODS = ("random", "direct_bio_rule", "greedy", "unguided_beam", "guided_beam")


def test_parse_and_distance():
    assert parse_pairs("((...))") == {(0, 6), (1, 5)}
    assert parse_pairs(".....") == set()

    for bad in ("((", "())", "((..[..))"):
        with pytest.raises(ValueError):
            parse_pairs(bad)

    structure_pairs = [
        ("(((...)))", "((.....))"),
        ("((....))((....))", "(((.((....)).)))"),
        ("..........", "(((....)))"),
        ("((.((....)).))", "((.((....)).))"),
    ]
    for target, pred in structure_pairs:
        dist = compare_pairs(parse_pairs(target), parse_pairs(pred))["distance"]
        assert dist == RNA.bp_distance(target, pred)


def test_mutation_and_locks():
    with pytest.raises(ValueError):
        apply_mutations("ACGU", [(0, "A")])
    with pytest.raises(ValueError):
        apply_mutations("ACGU", [(0, "T")])
    with pytest.raises(ValueError):
        apply_mutations("ACGU", [(1, "A"), (1, "U")])
    with pytest.raises(ValueError):
        apply_mutations("ACGU", [(4, "A")])

    target_structure = "((((((....))))))"
    wt_sequence = "GGGGGGAAAACCCCCC"
    mutated_seq = apply_mutations(wt_sequence, [(1, "A")])
    assert mutated_seq == "GAGGGGAAAACCCCCC"

    for method in METHODS:
        res = run_recovery(method, mutated_seq, target_structure, locked_positions=[1])
        assert res["initial_distance"] > 0
        assert res["best_sequence"][1] == "A"
        assert res["edit_count"] <= 3
        assert all(pos not in {1} for pos, _ in res["edits"])
        assert len(res["edits"]) == res["edit_count"]


def test_budget_and_fallback():
    target_structure = "((((((....))))))"
    mutated_seq = "GAGGGGAAAACCCCCC"

    for budget in (10, 128):
        for method in METHODS:
            res = run_recovery(
                method,
                mutated_seq,
                target_structure,
                locked_positions=[1],
                fold_budget=budget,
            )
            assert res["initial_distance"] > 0
            assert res["fold_calls"] <= budget
            assert res["final_distance"] <= res["initial_distance"]
            for k in (1, 2, 3):
                assert res["best_by_k"][k]["edit_count"] <= k

    for method in METHODS:
        res = run_recovery(
            method,
            mutated_seq,
            target_structure,
            locked_positions=[1],
            fold_budget=0,
        )
        assert res["initial_distance"] > 0
        assert res["outcome"] == "no_improvement"
        assert res["best_sequence"] == mutated_seq
        assert res["edit_count"] == 0
        assert res["fold_calls"] == 0


def test_harmless_handling():
    target_structure = "((((((....))))))"
    wt_sequence = "GGGGGGAAAACCCCCC"

    for method in METHODS:
        res = run_recovery(method, wt_sequence, target_structure, locked_positions=[1])
        assert res["outcome"] == "already_matches"
        assert res["fold_calls"] == 0
        assert res["recovery_pct"] is None
        assert res["edit_count"] == 0


def test_fold_ensemble_bounds():
    cases = [
        ("GGGAAACCC", "(((...)))"),
        ("G" * 20 + "A" * 50 + "C" * 20, "(" * 20 + "." * 50 + ")" * 20),
        ("A" * 35, "." * 35),
    ]
    for seq, target in cases:
        res = fold_ensemble(seq, target)
        assert math.isfinite(res["mfe"])
        assert math.isfinite(res["pf_energy"])
        assert math.isfinite(res["ensemble_defect"])
        assert math.isfinite(res["target_prob"])
        assert 0.0 <= res["ensemble_defect"] <= 1.0
        assert 0.0 <= res["target_prob"] <= 1.0
    assert fold_ensemble("A" * 35, "." * 35)["mfe"] == 0.0
