"""Command line shared by the revised figure scripts."""

import argparse

import matplotlib

from . import style


def run(make_figure, name, description=None):
    argparse.ArgumentParser(description=description).parse_args()
    matplotlib.use("Agg")
    print(style.save(make_figure(), name))
