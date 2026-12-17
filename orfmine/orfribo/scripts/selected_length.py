import argparse
import glob
import os
import re
import pandas as pd


def reading_file(files):
    for filename in files:
        match = re.search(r"Exome_(\d+)_reads\.stats$", filename)
        if not match:
            continue
        df = pd.read_csv(filename, sep=r"\s+", header=0)
        yield df, match.group(1)


def select_lengths(files, mean_threshold=None, median_threshold=None):
    selected = []
    for df, length in reading_file(files):
        mean_vals = df.loc[df["Metric"] == "Mean", "P0"].values
        median_vals = df.loc[df["Metric"] == "Median", "P0"].values
        if len(mean_vals) == 0 or len(median_vals) == 0:
            continue

        mean_p0 = float(mean_vals[0])
        median_p0 = float(median_vals[0])

        if mean_threshold is not None and mean_p0 < mean_threshold:
            continue
        if median_threshold is not None and median_p0 < median_threshold:
            continue
        selected.append(length)

    return sorted(set(selected), key=int)


def main():
    parser = argparse.ArgumentParser(
        description="Select read lengths meeting minimum Mean and/or Median P0 (%) phasing thresholds (>=)."
    )
    parser.add_argument("--directory", type=str, required=True, help="Directory containing Exome_*_reads.stats files.")
    parser.add_argument("--mean-threshold", type=float, default=None, help="Minimum Mean P0 (%%) threshold (>=).")
    parser.add_argument("--median-threshold", type=float, default=None, help="Minimum Median P0 (%%) threshold (>=).")
    # Legacy flags kept for backwards compatibility
    parser.add_argument("--mean", action="store_true", help="Legacy flag: filter on Mean P0 using --threshold.")
    parser.add_argument("--median", action="store_true", help="Legacy flag: filter on Median P0 using --threshold.")
    parser.add_argument("--both", action="store_true", help="Legacy flag: filter on Mean and Median P0 using --threshold.")
    parser.add_argument("--threshold", type=float, default=None, help="Legacy shared threshold for --mean/--median/--both.")
    parser.add_argument("--output", type=str, required=True, help="Path to output Selected_length.txt file.")
    args = parser.parse_args()

    mean_thr = args.mean_threshold
    median_thr = args.median_threshold

    if args.both:
        if mean_thr is None:
            mean_thr = args.threshold
        if median_thr is None:
            median_thr = args.threshold
    else:
        if args.mean and mean_thr is None:
            mean_thr = args.threshold
        if args.median and median_thr is None:
            median_thr = args.threshold

    if mean_thr is None and median_thr is None:
        parser.error("Provide --mean-threshold and/or --median-threshold (or legacy --mean/--median/--both with --threshold).")

    files = glob.glob(os.path.join(args.directory, "**", "*.stats"), recursive=True)
    selected = select_lengths(files, mean_threshold=mean_thr, median_threshold=median_thr)

    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    with open(args.output, "w") as out_fh:
        for length in selected:
            out_fh.write(f"{length}\n")


if __name__ == "__main__":
    main()
