"""A disk cache for the long calculations of the notebooks, built on joblib.Memory, so that rerunning a notebook or restyling a figure does not recompute
what is already known.

joblib stores each call in cache/ at the repository root (git-ignored), keyed by the function, its source code and its arguments (arrays by content). It does
not notice changes in the helpers a function calls, so `cached` adds one argument to the key: a fingerprint of the code of the physics modules (skymapUtils,
tilingUtils, tspUtils, ctaUtils, addendumUtils, tileXUtils, each without docstrings and comments) and of the cached function's own file. Changing any of that
code recomputes; editing a docstring or a comment does not. Delete cache/ to start afresh.
"""
import ast
import functools
import hashlib
import inspect
import time
from pathlib import Path

import numpy as np
from joblib import Memory

cacheDirectory = Path(__file__).resolve().parent.parent / "cache"
memory = Memory(cacheDirectory, verbose=0)
physicsModules = ("skymapUtils.py", "tilingUtils.py", "tspUtils.py", "ctaUtils.py", "addendumUtils.py", "tileXUtils.py")


def codeFingerprint(path):
    """SHA-256 of the code of a Python file without its docstrings and comments: the dump of its syntax tree with every docstring removed (comments are not
    in the tree), so that editing documentation keeps the cached results."""
    tree = ast.parse(Path(path).read_text())
    for node in ast.walk(tree):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef, ast.Module)) and ast.get_docstring(node) is not None:
            node.body = node.body[1:] or [ast.Pass()]
    return hashlib.sha256(ast.dump(tree).encode()).hexdigest()


def cached(function):
    """Decorator: function(*arguments, **keywords) is stored by joblib.Memory and read back when the same call is made again with the same code.

    The joblib key covers the function's source and its arguments; the fingerprint of the physics modules and of the function's own file (codeFingerprint) is
    passed as an extra argument so that changes in the helpers it calls also recompute. It does not cover data read from disk inside the function.
    """
    folder = Path(__file__).resolve().parent
    ownFile = Path(inspect.getsourcefile(function) or "").resolve()
    files = sorted({folder / name for name in physicsModules if (folder / name).exists()} | ({ownFile} if ownFile.is_file() else set()))
    codeVersion = hashlib.sha256("".join(codeFingerprint(path) for path in files).encode()).hexdigest()

    def withCodeVersion(codeVersion, *arguments, **keywords):
        """The call joblib stores: codeVersion only enters the key."""
        return function(*arguments, **keywords)

    withCodeVersion.__module__, withCodeVersion.__qualname__, withCodeVersion.__name__ = function.__module__, function.__qualname__, function.__name__
    stored = memory.cache(withCodeVersion)

    @functools.wraps(function)
    def wrapper(*arguments, **keywords):
        """The cached call: returns the stored result for these arguments and this code, or computes, stores and returns it."""
        return stored(codeVersion, *arguments, **keywords)
    return wrapper


@cached
def timedPlan(plannerName, probability, telescope, *arguments):
    """One plan of tilingUtils (plannerName is "tilepyPlan", "slewAwarePlan" or "rasterPlan"), cached, with the wall time it took to compute.

    Inputs: the map (probability per pixel), the Telescope, and the planner's remaining positional arguments (budget in s, candidate grid resolution).
    Output: (centres, time at the end of each exposure in s, probability added by each tile, compute time in s). A result read from the cache carries the
    compute time of the run that made it.
    """
    import tilingUtils
    import tspUtils
    # Compile the numba functions first, so the time measures the plan, not the compilation (a few seconds on the first call of a session).
    tinyMatrix = np.ones((5, 5)) - np.eye(5)
    tspUtils.solve(tinyMatrix, 10)
    tspUtils.latencySearch(tinyMatrix, np.ones(5), np.arange(5), 1.0)
    start = time.perf_counter()
    result = getattr(tilingUtils, plannerName)(probability, telescope, *arguments)
    return result + (time.perf_counter() - start,)
