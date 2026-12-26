import random
import time

from src.config import (
    BEAM_WIDTH,
    BRANCH_LIMIT,
    FOLD_BUDGET,
    MAX_EDITS,
    SEARCH_SEED,
    VALID_PAIRS,
)
from src.mutation_engine import apply_mutations
from src.rna_folding import compare_pairs, fold_mfe, parse_pairs


def search_key(entry):
    return (entry["distance"], -entry["f1"], entry["edit_count"], entry["sequence"])


def generate_moves(sequence, target_pairs, locked, edited, k_left):
    moves = []
    if k_left >= 1:
        for pos in range(len(sequence)):
            if pos in locked or pos in edited:
                continue
            ref_base = sequence[pos]
            for base in "ACGU":
                if base != ref_base:
                    moves.append(((pos, base),))

    if k_left >= 2:
        sorted_pairs = sorted(target_pairs)
        sorted_valid = sorted(VALID_PAIRS)
        for i, j in sorted_pairs:
            if i in locked or j in locked or i in edited or j in edited:
                continue
            for pair_bases in sorted_valid:
                if pair_bases[0] != sequence[i] and pair_bases[1] != sequence[j]:
                    moves.append(((i, pair_bases[0]), (j, pair_bases[1])))

    return moves


def score_move_guidance(
    parent_seq, cand_seq, changed_pos, target_pairs, lost_pairs, unexpected_pairs
):
    wobble_or_au = {"AU", "UA", "GU", "UG"}
    gc_pairs = {"GC", "CG"}

    broken_compat = 0
    for i, j in target_pairs:
        if (parent_seq[i] + parent_seq[j]) in VALID_PAIRS and (
            cand_seq[i] + cand_seq[j]
        ) not in VALID_PAIRS:
            broken_compat += 1

    restored = 0
    strengthened = 0
    for i, j in lost_pairs:
        old_pair = parent_seq[i] + parent_seq[j]
        new_pair = cand_seq[i] + cand_seq[j]
        if old_pair not in VALID_PAIRS and new_pair in VALID_PAIRS:
            restored += 1
        if old_pair in wobble_or_au and new_pair in gc_pairs:
            strengthened += 1

    lost_sites = {idx for pair in lost_pairs for idx in pair}
    unexp_sites = {idx for pair in unexpected_pairs for idx in pair}
    hits_lost = sum(1 for p in changed_pos if p in lost_sites)
    hits_unexp = sum(1 for p in changed_pos if p in unexp_sites)
    return (-broken_compat, restored, strengthened, hits_lost, hits_unexp)


def _build_entry(sequence, edits, fold_res, target_pairs, d0):
    cmp_res = compare_pairs(target_pairs, parse_pairs(fold_res["structure"]))
    dist = int(cmp_res["distance"])
    if d0 == 0:
        outcome = "already_matches"
        recovery_pct = None
    elif dist == 0:
        outcome = "exact_match"
        recovery_pct = 100.0
    elif dist < d0:
        outcome = "partial_recovery"
        recovery_pct = 100.0 * (d0 - dist) / d0
    else:
        outcome = "no_improvement"
        recovery_pct = 100.0 * (d0 - dist) / d0

    return {
        "sequence": sequence,
        "structure": fold_res["structure"],
        "mfe": float(fold_res["mfe"]),
        "distance": dist,
        "f1": float(cmp_res["f1"]),
        "edits": sorted(edits),
        "edit_count": len(edits),
        "edited_set": frozenset(p for p, _ in edits),
        "outcome": outcome,
        "recovery_pct": recovery_pct,
    }


def _select_best(entries, seed_entry, d0):
    improving = [e for e in entries if e["distance"] < d0]
    if not improving:
        return seed_entry
    return min(improving, key=search_key)


def _direct_bio_moves(mutated_seq, target_pairs, locked, max_edits):
    pair_rank = {"GC": 0, "CG": 1, "AU": 2, "UA": 3, "GU": 4, "UG": 5}
    ordered_pairs = ["GC", "CG", "AU", "UA", "GU", "UG"]

    broken_pairs = [
        (i, j)
        for (i, j) in sorted(target_pairs)
        if (mutated_seq[i] + mutated_seq[j]) not in VALID_PAIRS
    ]

    single_moves = []
    per_pair_flips = {}
    for i, j in broken_pairs:
        local = []
        if i not in locked:
            for base in "ACGU":
                pair_str = base + mutated_seq[j]
                if base != mutated_seq[i] and pair_str in VALID_PAIRS:
                    local.append((pair_rank[pair_str], i, base, ((i, base),)))
        if j not in locked:
            for base in "ACGU":
                pair_str = mutated_seq[i] + base
                if base != mutated_seq[j] and pair_str in VALID_PAIRS:
                    local.append((pair_rank[pair_str], j, base, ((j, base),)))
        local.sort(key=lambda item: (item[0], item[1], item[2]))
        flips = [item[3] for item in local]
        per_pair_flips[(i, j)] = flips
        if max_edits >= 1:
            single_moves.extend(flips)

    reset_moves = []
    cross_moves = []
    if max_edits >= 2:
        for i, j in broken_pairs:
            if i in locked or j in locked:
                continue
            for pair_str in ordered_pairs:
                if pair_str[0] != mutated_seq[i] and pair_str[1] != mutated_seq[j]:
                    reset_moves.append(tuple(sorted(((i, pair_str[0]), (j, pair_str[1])))))

        if len(broken_pairs) >= 2:
            for idx1 in range(len(broken_pairs)):
                for idx2 in range(idx1 + 1, len(broken_pairs)):
                    for m1 in per_pair_flips[broken_pairs[idx1]]:
                        for m2 in per_pair_flips[broken_pairs[idx2]]:
                            cross_moves.append(tuple(sorted(m1 + m2)))

    seen = set()
    unique_moves = []
    for move in single_moves + reset_moves + cross_moves:
        key = tuple(sorted(move))
        if key not in seen:
            seen.add(key)
            unique_moves.append(key)
    return unique_moves


def run_recovery(
    method_name,
    mutated_seq,
    target_structure,
    locked_positions,
    max_edits=MAX_EDITS,
    fold_budget=FOLD_BUDGET,
    beam_width=BEAM_WIDTH,
    branch_limit=BRANCH_LIMIT,
    seed=SEARCH_SEED,
    seed_fold=None,
):
    start_t = time.perf_counter()
    valid_methods = ("random", "direct_bio_rule", "greedy", "unguided_beam", "guided_beam")
    if method_name not in valid_methods:
        raise ValueError(f"Unknown method_name: {method_name!r}")
    if len(mutated_seq) != len(target_structure):
        raise ValueError("Sequence and target structure lengths must match")

    target_pairs = parse_pairs(target_structure)
    locked = frozenset(int(p) for p in locked_positions)
    for pos in locked:
        if pos < 0 or pos >= len(mutated_seq):
            raise ValueError(f"Locked position out of range: {pos}")

    if seed_fold is None:
        seed_fold = fold_mfe(mutated_seq)
    seed_cmp = compare_pairs(target_pairs, parse_pairs(seed_fold["structure"]))
    d0 = int(seed_cmp["distance"])
    seed_entry = _build_entry(mutated_seq, [], seed_fold, target_pairs, d0)

    if d0 == 0:
        best_by_k = {k: seed_entry for k in range(1, max_edits + 1)}
        return {
            "method": method_name,
            "outcome": "already_matches",
            "initial_distance": 0,
            "final_distance": 0,
            "initial_f1": seed_entry["f1"],
            "final_f1": seed_entry["f1"],
            "recovery_pct": None,
            "best_sequence": seed_entry["sequence"],
            "best_structure": seed_entry["structure"],
            "best_mfe": seed_entry["mfe"],
            "edits": seed_entry["edits"],
            "edit_count": 0,
            "fold_calls": 0,
            "best_by_k": best_by_k,
            "runtime_sec": float(time.perf_counter() - start_t),
        }

    rng = random.Random(seed)
    cache = {mutated_seq: seed_entry}
    archive = [seed_entry]
    folds_used = 0

    def eval_move(parent_entry, move):
        nonlocal folds_used
        new_edits = sorted(parent_entry["edits"] + list(move))
        cand_seq = apply_mutations(parent_entry["sequence"], move)
        if cand_seq in cache:
            return cache[cand_seq], False
        if folds_used >= fold_budget:
            return None, True
        res = fold_mfe(cand_seq)
        folds_used += 1
        entry = _build_entry(cand_seq, new_edits, res, target_pairs, d0)
        cache[cand_seq] = entry
        archive.append(entry)
        return entry, False

    if method_name == "random":
        expandable = [seed_entry] if max_edits > 0 else []
        while folds_used < fold_budget and expandable:
            parent = rng.choice(expandable)
            k_left = max_edits - parent["edit_count"]
            moves = generate_moves(
                parent["sequence"], target_pairs, locked, parent["edited_set"], k_left
            )
            unvisited = [
                m for m in moves if apply_mutations(parent["sequence"], m) not in cache
            ]
            if not unvisited:
                expandable.remove(parent)
                continue
            move = rng.choice(unvisited)
            entry, stopped = eval_move(parent, move)
            if stopped:
                break
            if entry["distance"] == 0:
                break
            if entry["edit_count"] < max_edits:
                expandable.append(entry)

    elif method_name == "direct_bio_rule":
        for move in _direct_bio_moves(mutated_seq, target_pairs, locked, max_edits):
            if folds_used >= fold_budget:
                break
            entry, stopped = eval_move(seed_entry, move)
            if stopped or entry["distance"] == 0:
                break

    elif method_name == "greedy":
        current = seed_entry
        while (
            current["edit_count"] < max_edits
            and current["distance"] > 0
            and folds_used < fold_budget
        ):
            edits_left = max_edits - current["edit_count"]
            moves = generate_moves(
                current["sequence"],
                target_pairs,
                locked,
                current["edited_set"],
                edits_left,
            )
            unvisited = [
                m for m in moves if apply_mutations(current["sequence"], m) not in cache
            ]
            if not unvisited:
                break
            rng.shuffle(unvisited)

            improved_child = None
            for idx in range(0, len(unvisited), branch_limit):
                if folds_used >= fold_budget:
                    break
                batch = unvisited[idx : idx + branch_limit]
                evaluated = []
                for move in batch:
                    entry, stopped = eval_move(current, move)
                    if stopped:
                        break
                    evaluated.append(entry)
                    if entry["distance"] == 0:
                        break
                improving = [e for e in evaluated if e["distance"] < current["distance"]]
                if improving:
                    improved_child = min(improving, key=search_key)
                    break

            if improved_child is not None:
                current = improved_child
            else:
                break

    else:
        buckets = {k: [] for k in range(max_edits + 1)}
        buckets[0] = [seed_entry]
        found_exact = False

        for parent_k in range(max_edits):
            if folds_used >= fold_budget or found_exact:
                break
            limit_parents = 1 if parent_k == 0 else beam_width
            parents = sorted(buckets[parent_k], key=search_key)[:limit_parents]

            for parent in parents:
                if folds_used >= fold_budget or found_exact:
                    break
                k_left = max_edits - parent["edit_count"]
                moves = generate_moves(
                    parent["sequence"],
                    target_pairs,
                    locked,
                    parent["edited_set"],
                    k_left,
                )
                candidates = []
                for move in moves:
                    cand_seq = apply_mutations(parent["sequence"], move)
                    if cand_seq not in cache:
                        candidates.append((move, cand_seq))
                if not candidates:
                    continue

                if method_name == "unguided_beam":
                    rng.shuffle(candidates)
                    chosen = [m for m, _ in candidates[:branch_limit]]
                else:
                    parent_cmp = compare_pairs(
                        target_pairs, parse_pairs(parent["structure"])
                    )
                    scored = []
                    for move, cand_seq in candidates:
                        g_score = score_move_guidance(
                            parent["sequence"],
                            cand_seq,
                            [p for p, _ in move],
                            target_pairs,
                            parent_cmp["lost"],
                            parent_cmp["unexpected"],
                        )
                        scored.append((g_score, -len(move), cand_seq, move))
                    scored.sort(key=lambda item: (item[0], item[1], item[2]), reverse=True)
                    if branch_limit >= 2 and k_left >= 2:
                        chosen = []
                        coupled_taken = 0
                        coupled_cap = branch_limit // 2
                        leftover = []
                        for _, _, _, move in scored:
                            if len(chosen) >= branch_limit:
                                break
                            if len(move) == 2:
                                if coupled_taken < coupled_cap:
                                    chosen.append(move)
                                    coupled_taken += 1
                                else:
                                    leftover.append(move)
                            else:
                                chosen.append(move)
                        if len(chosen) < branch_limit and leftover:
                            chosen.extend(leftover[: branch_limit - len(chosen)])
                    else:
                        chosen = [item[3] for item in scored[:branch_limit]]

                for move in chosen:
                    entry, stopped = eval_move(parent, move)
                    if stopped:
                        found_exact = True
                        break
                    buckets[entry["edit_count"]].append(entry)
                    if entry["distance"] == 0:
                        found_exact = True
                        break

    best_by_k = {
        k: _select_best([e for e in archive if e["edit_count"] <= k], seed_entry, d0)
        for k in range(1, max_edits + 1)
    }
    best = best_by_k[max_edits]
    return {
        "method": method_name,
        "outcome": best["outcome"],
        "initial_distance": d0,
        "final_distance": best["distance"],
        "initial_f1": seed_entry["f1"],
        "final_f1": best["f1"],
        "recovery_pct": best["recovery_pct"],
        "best_sequence": best["sequence"],
        "best_structure": best["structure"],
        "best_mfe": best["mfe"],
        "edits": best["edits"],
        "edit_count": best["edit_count"],
        "fold_calls": folds_used,
        "best_by_k": best_by_k,
        "runtime_sec": float(time.perf_counter() - start_t),
    }
