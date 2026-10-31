"""The original figure scripts, loaded by path so the revised scripts can reuse their analyses.

The revised scripts share the original scripts' names, so a plain ``import fig1_region_overlap``
would find whichever comes first on ``sys.path``; each original is loaded here as
``original_<name>`` instead.
"""

import importlib.util
import sys

from .. import config

SCRIPTS = config.REPO_ROOT / "scripts"


def load(name):
    """The module of scripts/<name>.py."""
    key = f"original_{name}"
    if key not in sys.modules:
        spec = importlib.util.spec_from_file_location(key, SCRIPTS / f"{name}.py")
        module = importlib.util.module_from_spec(spec)
        sys.modules[key] = module
        spec.loader.exec_module(module)
    return sys.modules[key]
