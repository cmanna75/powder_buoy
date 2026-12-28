"""Exploratory: pool both eras after confirmation (MET-006, not confirmatory)."""

import numpy as np

from src.exp002 import association as assoc
from src.exp002 import data as d
from src.exp002 import run


def main():
    """Run the scan and the lore outcomes on all 37 winters together."""
    buoys, inc = run.load()
    thr = run.threshold_for(buoys["51001"])
    a = run.pop_arrays(buoys["51001"], run.DEV, thr)
    b = run.pop_arrays(buoys["51101"], run.TEST, thr)
    onset, hot = (np.concatenate(x) for x in zip(a, b))
    winters = run.DEV + run.TEST
    y, _ = run.outcomes(inc, winters)
    res = assoc.shuffle_test(onset, hot, run.cube(y, winters))
    lore = assoc.shuffle_test(
        onset, hot, run.cube(run.lore_outcomes(inc, winters), winters)
    )
    frame = run.scan_frame(res)
    frame.to_csv(d.OUT / "pooled_scan.csv")
    run.scan_frame(lore).to_csv(d.OUT / "pooled_lore.csv")
    print(frame.round(3).to_string())
    print(run.scan_frame(lore).round(3).to_string())


if __name__ == "__main__":
    main()
