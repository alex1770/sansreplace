import sys
from pathlib import Path
import read_results
import plot_anim

if len(sys.argv)!=3:
  raise RuntimeError(f"{sys.argv[0]} resultdir imageoutputfile")

resdir=sys.argv[1]
outfile=sys.argv[2]

algs, data = read_results.read_for_plot(Path(resdir))

plot_anim.plot(
    algs, data,
    "C++, sorted order",
    Path(outfile)
)
