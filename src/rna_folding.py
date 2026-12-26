import RNA

from src.config import DANGLES, TEMPERATURE, VALID_PAIRS


def parse_pairs(structure):
    stack = []
    pairs = set()
    for idx, ch in enumerate(structure):
        if ch == "(":
            stack.append(idx)
        elif ch == ")":
            if not stack:
                raise ValueError(f"Unmatched ')' at position {idx}")
            open_idx = stack.pop()
            pairs.add((open_idx, idx))
        elif ch != ".":
            raise ValueError(f"Invalid dot-bracket character {ch!r} at position {idx}")
    if stack:
        raise ValueError(f"Unclosed '(' at position {stack[-1]}")
    return pairs


def compare_pairs(target_pairs, pred_pairs):
    retained = target_pairs & pred_pairs
    lost = target_pairs - pred_pairs
    unexpected = pred_pairs - target_pairs
    distance = len(lost) + len(unexpected)
    denom = len(target_pairs) + len(pred_pairs)
    f1 = (2.0 * len(retained) / denom) if denom > 0 else 1.0
    return {
        "retained": retained,
        "lost": lost,
        "unexpected": unexpected,
        "distance": distance,
        "f1": f1,
    }


def _make_model():
    md = RNA.md()
    md.temperature = TEMPERATURE
    md.dangles = DANGLES
    md.circ = 0
    md.noGU = 0
    return md


def fold_mfe(sequence):
    structure, mfe = RNA.fold_compound(sequence, _make_model()).mfe()
    return {"structure": structure, "mfe": float(mfe)}


def fold_ensemble(sequence, target_structure):
    if len(sequence) != len(target_structure):
        raise ValueError("Sequence and structure lengths must match")
    fc = RNA.fold_compound(sequence, _make_model())
    mfe_structure, mfe = fc.mfe()
    # Rescale Boltzmann factors before partition function to prevent overflow on strong stems.
    fc.exp_params_rescale(mfe)
    _, pf_energy = fc.pf()
    ensemble_defect = float(fc.ensemble_defect(target_structure))
    target_prob = float(fc.pr_structure(target_structure))
    return {
        "mfe_structure": mfe_structure,
        "mfe": float(mfe),
        "pf_energy": float(pf_energy),
        "ensemble_defect": ensemble_defect,
        "target_prob": target_prob,
    }


def target_compatible(sequence, target_structure):
    if len(sequence) != len(target_structure):
        return False
    pairs = parse_pairs(target_structure)
    for i, j in pairs:
        if j - i <= 3:
            return False
        if (sequence[i] + sequence[j]) not in VALID_PAIRS:
            return False
    return True
