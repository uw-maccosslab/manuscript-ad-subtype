"""Command line shared by the figure scripts."""

import argparse

import matplotlib

from . import plotting


def run(make_figure, name, description=None):
    argparse.ArgumentParser(description=description).parse_args()
    matplotlib.use("Agg")
    print(plotting.save(make_figure(), name))
