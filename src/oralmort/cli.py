"""Command-line interface: oralmort {evalue,bias,power,cohort}."""

from __future__ import annotations

import argparse
import json
import math
import sys

from .evalue import bias_adjusted, bounding_factor, evalue_estimate
from .power import interaction_power


def _pos(x: str) -> float:
    v = float(x)
    if not (math.isfinite(v) and v > 0):
        raise argparse.ArgumentTypeError("must be a finite number > 0")
    return v


def _prob(x: str) -> float:
    v = float(x)
    if not (math.isfinite(v) and 0 < v < 1):
        raise argparse.ArgumentTypeError("must be between 0 and 1 (exclusive)")
    return v


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="oralmort", description="Bias analysis for oral-health practice and mortality studies "
                                "(research and education use only).")
    sub = p.add_subparsers(dest="cmd", required=True)
    e = sub.add_parser("evalue", help="E-value for a hazard ratio or risk ratio and its CI")
    e.add_argument("--hr", type=_pos, required=True, help="estimate (HR, or RR with --rr)")
    e.add_argument("--lower", type=_pos)
    e.add_argument("--upper", type=_pos)
    e.add_argument("--common", action="store_true", help="outcome is common (>15%% by end of follow-up): convert HR to RR")
    e.add_argument("--rr", action="store_true", help="the estimate is a risk ratio")
    b = sub.add_parser("bias", help="estimate after an unmeasured confounder of given strength (bounding factor)")
    b.add_argument("--hr", type=_pos, required=True)
    b.add_argument("--rr-ud", type=float, required=True, help="confounder-outcome risk ratio (>= 1)")
    b.add_argument("--rr-eu", type=float, required=True, help="exposure-confounder risk ratio (>= 1)")
    w = sub.add_parser("power", help="power to detect effect modification of an HR by a binary moderator")
    w.add_argument("--n", type=int, required=True)
    w.add_argument("--p-exposed", type=_prob, required=True)
    w.add_argument("--p-moderator", type=_prob, required=True)
    w.add_argument("--risk", type=_prob, required=True, help="cumulative risk of death among the unexposed")
    w.add_argument("--hr", type=_pos, required=True, help="HR in the reference moderator level")
    w.add_argument("--ratio", type=_pos, required=True, help="ratio of HRs to detect")
    w.add_argument("--alpha", type=_prob, default=0.05)
    c = sub.add_parser("cohort", help="build the NHANES 2011-2014 cohort from downloaded files and print the flow")
    c.add_argument("--raw", default="data/raw")
    c.add_argument("--min-age", type=int, default=65)
    return p


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        if args.cmd == "evalue":
            if (args.lower is None) != (args.upper is None):
                raise ValueError("give both --lower and --upper, or neither")
            if args.rr and args.common:
                raise ValueError("--common applies to hazard ratios only; do not combine it with --rr")
            out = evalue_estimate(args.hr, args.lower, args.upper, rare=not args.common,
                                  kind="rr" if args.rr else "hr").to_dict()
        elif args.cmd == "bias":
            out = {"estimate": args.hr, "bounding_factor": bounding_factor(args.rr_ud, args.rr_eu),
                   "most_conservative_adjusted": bias_adjusted(args.hr, args.rr_ud, args.rr_eu)}
        elif args.cmd == "power":
            if args.n < 10:
                raise ValueError("--n must be at least 10")
            out = interaction_power(args.n, args.p_exposed, args.p_moderator, args.risk, args.hr, args.ratio, args.alpha)
        else:
            from .nhanes import build_cohort

            d, flow = build_cohort(args.raw, args.min_age)
            out = {"flow": flow, "deaths": int(d["died"].sum())}
    except (ValueError, KeyError, OSError, ArithmeticError) as exc:
        print(f"oralmort: error: {exc}", file=sys.stderr)
        return 2
    try:
        text = json.dumps(out, indent=2, allow_nan=False)
    except ValueError:
        print("oralmort: error: result is not finite for these inputs (values too extreme)", file=sys.stderr)
        return 2
    try:
        print(text)
    except BrokenPipeError:
        return 0
    return 0
