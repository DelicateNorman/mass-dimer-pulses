"""Negative controls: near-correct data should not pass this small-radius proof."""

import json
from pathlib import Path
import runpy


def test():
    lib = runpy.run_path(str(Path(__file__).with_name("certify.py")))
    arb = lib["arb"]
    base = [arb(v) for v in json.loads(Path("case8.json").read_text())]
    for i in [-1, 0, 14]:
        z = base[:]
        z[i] += arb("1e-20")
        try:
            lib["verify"](z)
        except AssertionError as e:
            assert str(e) == "insufficient residual bound"
            print("rejected 1e-20 perturbation at index", i)
        else:
            raise AssertionError("accepted altered data")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    test()
