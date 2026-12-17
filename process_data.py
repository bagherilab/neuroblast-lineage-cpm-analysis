"""Turn raw data into the tables and grids the figures use.

    python process_data.py simulations     data/simulations -> data/processed/simulations
    python process_data.py experimental    data/raw_experimental -> data/processed/experimental
"""

import argparse
import sys

from analysis import metrics, paths, simulations
from analysis.conditions import load_simulations
from analysis.experimental import pipeline


def process_simulations(workers: int | None) -> None:
    table = load_simulations(include_extra=True).drop_duplicates(["condition", "rule"])
    found, missing = [], []
    for row in table.itertuples():
        seeds = simulations.list_seeds(row.condition, row.rule)
        (found if seeds else missing).append((row.condition, row.rule, row.shown))
        if 0 < len(seeds) < 50:
            print(f"Only {len(seeds)} of 50 simulations found for {row.condition} / {row.rule}.")
    if not found:
        sys.exit(f"No simulations in {paths.SIMULATIONS}.\n"
                 "Run ./run_simulations.sh or python download_data.py first.")
    for condition, rule, shown in missing:
        print(f"Not found{'' if shown else ' (not plotted in the paper)'}: {condition} / {rule}")

    measured = metrics.measure_all([pair[:2] for pair in found], workers)
    paths.PROCESSED_SIM.mkdir(parents=True, exist_ok=True)
    output = paths.PROCESSED_SIM / "metrics.csv"
    measured.to_csv(output, index=False)
    print(f"Measured {len(measured)} simulations. Saved {output}")


def process_experimental(workers: int | None) -> None:
    if not pipeline.find_lobes(paths.RAW_EXP):
        sys.exit(f"No raw data in {paths.RAW_EXP}.\nRun python download_data.py raw-experimental first.")
    kept, rejected = pipeline.process_all(workers)
    print(f"Kept {len(kept)} of {len(kept) + len(rejected)} lineages. Saved to {paths.PROCESSED_EXP}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("data", choices=["simulations", "experimental"])
    parser.add_argument("--workers", type=int, help="number of processes (default: one per CPU core)")
    args = parser.parse_args()
    if args.data == "simulations":
        process_simulations(args.workers)
    else:
        process_experimental(args.workers)


if __name__ == "__main__":
    main()
