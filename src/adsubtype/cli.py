"""Command line shared by the figure scripts."""

import argparse

import matplotlib

from . import config, plotting


def run(make_figure, name, description=None):
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("--analysis", choices=[*config.ANALYSES, "both"], default="both",
                        help="PRISM analysis to plot (default: both)")
    args = parser.parse_args()
    matplotlib.use("Agg")
    analyses = list(config.ANALYSES) if args.analysis == "both" else [args.analysis]
    for analysis in analyses:
        fig = make_figure(analysis)
        print(plotting.save(fig, analysis, name))
