#!/usr/bin/env python3
"""Validate cp_output.txt at timestep 1.0000e-12 against reference values.

Compatible with Python 3.6+ using only the standard library.
"""

import argparse
import sys
from decimal import Decimal, InvalidOperation
from pathlib import Path
from typing import List, Optional, Tuple

TARGET_TIME = "1.0000e-12"
REF_PRESSURE = Decimal("157203191.80025804")
REF_PRESSURE_PREFIX = "157203191.80025"  # First 14 significant digits
REF_PE = Decimal("-51311.54755276")
REF_TOTAL_E = Decimal("-43214.91285866")
DEFAULT_ENERGY_TOL = Decimal("0.00000009")  # < 1e-7 (last-digit tolerance at 8 dp)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Validate cp_output.txt final line (1.0000e-12) for P(t) "
            "(first 14 digits exact), Potential En., and Total En."
        )
    )
    parser.add_argument(
        "output_file",
        nargs="?",
        default="cp_output.txt",
        help="Path to cp_output.txt (default: cp_output.txt)",
    )
    parser.add_argument(
        "--energy-tol",
        type=Decimal,
        default=DEFAULT_ENERGY_TOL,
        help=(
            "Absolute tolerance for Potential En. and Total En. "
            "(default: {})".format(DEFAULT_ENERGY_TOL)
        ),
    )
    return parser.parse_args()


def find_target_line(path: Path) -> Tuple[int, List[str]]:
    if not path.is_file():
        raise FileNotFoundError("File not found: {}".format(path))

    target_match: Optional[Tuple[int, List[str]]] = None
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line_no, raw_line in enumerate(fh, start=1):
            tokens = raw_line.strip().split()
            if tokens and tokens[0] == TARGET_TIME:
                target_match = (line_no, tokens)

    if target_match is None:
        raise ValueError(
            "Timestep line '{}' not found in {}".format(TARGET_TIME, path)
        )

    line_no, tokens = target_match
    if len(tokens) != 6:
        raise ValueError(
            "Expected 6 columns on line {} ({}), found {}: {}".format(
                line_no, TARGET_TIME, len(tokens), tokens
            )
        )

    for idx, tok in enumerate(tokens):
        try:
            Decimal(tok)
        except InvalidOperation as exc:
            raise ValueError(
                "Non-numeric token in column {} on line {}: {!r}".format(
                    idx, line_no, tok
                )
            ) from exc

    return line_no, tokens


def count_sig_digits_prefix(value_str: str) -> str:
    """Return the string representation keeping the first 14 significant digits."""
    s = value_str.strip()
    if s.startswith(("+", "-")):
        sign = s[0]
        body = s[1:]
    else:
        sign = ""
        body = s

    out: List[str] = []
    sig_count = 0
    started = False
    for ch in body:
        if ch == ".":
            out.append(ch)
            continue
        if ch.isdigit():
            if not started and ch == "0":
                out.append(ch)
                continue
            started = True
            if sig_count < 14:
                out.append(ch)
                sig_count += 1
            else:
                break
        else:
            break
    return sign + "".join(out)


def main() -> int:
    args = parse_args()
    path = Path(args.output_file)

    try:
        line_no, tokens = find_target_line(path)
    except (FileNotFoundError, ValueError) as exc:
        print("FAIL: {}".format(exc), file=sys.stderr)
        return 1

    # Columns: 0: time, 1: T(t), 2: P(t), 3: KE, 4: PE, 5: Total En.
    p_str, pe_str, te_str = tokens[2], tokens[4], tokens[5]
    p_val = Decimal(p_str)
    pe_val = Decimal(pe_str)
    te_val = Decimal(te_str)

    p_prefix = count_sig_digits_prefix(p_str)
    p_ok = p_prefix == REF_PRESSURE_PREFIX
    p_diff = p_val - REF_PRESSURE

    pe_diff = pe_val - REF_PE
    pe_ok = abs(pe_diff) <= args.energy_tol

    te_diff = te_val - REF_TOTAL_E
    te_ok = abs(te_diff) <= args.energy_tol

    print("File: {} (line {}, time = {})".format(path, line_no, tokens[0]))
    print("  T(t) [info]: {} | KE [info]: {}".format(tokens[1], tokens[3]))
    print("  Energy tolerance: +/- {}".format(args.energy_tol))
    print("-" * 88)
    print(
        "{:<15} {:>20} {:>20} {:>18} {:>8}".format(
            "Metric", "Got", "Reference", "Diff (Got-Ref)", "Status"
        )
    )
    print("-" * 88)
    print(
        "{:<15} {:>20} {:>20} {:>+18} {:>8}".format(
            "P(t) [14 dig]",
            p_str,
            str(REF_PRESSURE),
            p_diff,
            "PASS" if p_ok else "FAIL",
        )
    )
    print(
        "{:<15} {:>20} {:>20} {:>+18} {:>8}".format(
            "Potential En.",
            pe_str,
            str(REF_PE),
            pe_diff,
            "PASS" if pe_ok else "FAIL",
        )
    )
    print(
        "{:<15} {:>20} {:>20} {:>+18} {:>8}".format(
            "Total En.",
            te_str,
            str(REF_TOTAL_E),
            te_diff,
            "PASS" if te_ok else "FAIL",
        )
    )
    print("-" * 88)

    if not p_ok:
        print(
            "  P(t) 14-digit prefix mismatch: got '{}', expected '{}'".format(
                p_prefix, REF_PRESSURE_PREFIX
            )
        )

    all_ok = p_ok and pe_ok and te_ok
    if all_ok:
        print("VERDICT: PASS")
        return 0

    print("VERDICT: FAIL")
    return 1


if __name__ == "__main__":
    sys.exit(main())
