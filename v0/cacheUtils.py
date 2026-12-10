"""A disk cache for the plans the notebooks compute, so that rerunning a notebook or restyling a figure does not recompute what is already known.

Results are stored in cache/ at the repository root (git-ignored), one file per call. The key is a hash of the cached function's name, the code of
the physics modules (skymapUtils, tilingUtils, tspUtils and the module of the function, each without docstrings and comments) and the arguments
(arrays by content, anything else by its pickle). A change to any of that code or to any argument gives a new key; delete the folder to clear the cache.
"""
import ast
import functools
import hashlib
import inspect
import pickle
from pathlib import Path

import numpy as np

cacheDirectory = Path(__file__).resolve().parent.parent / "cache"
physicsModules = ("skymapUtils.py", "tilingUtils.py", "tspUtils.py")      # the code a cached plan depends on


def fingerprint(value):
    """Bytes that identify an argument: arrays by dtype, shape and contents, lists, tuples and dictionaries item by item, anything else by its pickle."""
    if isinstance(value, np.ndarray):
        return value.dtype.str.encode() + str(value.shape).encode() + np.ascontiguousarray(value).tobytes()
    if isinstance(value, (list, tuple)):
        return b"(" + b",".join(fingerprint(item) for item in value) + b")"
    if isinstance(value, dict):
        return b"{" + b",".join(fingerprint(key) + b":" + fingerprint(value[key]) for key in sorted(value)) + b"}"
    return pickle.dumps(value)


def codeFingerprint(path):
    """Bytes that identify the code of a Python file but not its documentation: the dump of its syntax tree with every docstring removed
    (comments are not in the tree), so editing a docstring or a comment keeps the cached results."""
    tree = ast.parse(Path(path).read_text())
    for node in ast.walk(tree):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef, ast.Module)) and ast.get_docstring(node) is not None:
            node.body = node.body[1:] or [ast.Pass()]
    return ast.dump(tree).encode()


def cached(function):
    """Decorator that stores function(*arguments, **keywords) on disk and reads it back when the same call is made again with the same code.

    The key covers the function's name, the code of its own file and of the physics modules (codeFingerprint), and the arguments (fingerprint).
    It does not cover data read from disk inside the function or global state such as random seeds set outside it.
    """
    folder = Path(__file__).resolve().parent
    files = {folder / name for name in physicsModules} | {Path(inspect.getsourcefile(function)).resolve()}
    source = b"".join(codeFingerprint(path) for path in sorted(files))

    @functools.wraps(function)
    def wrapper(*arguments, **keywords):
        """The cached call: returns the stored result for these arguments and this code, or computes, stores and returns it."""
        key = hashlib.sha256(function.__qualname__.encode() + source + fingerprint(arguments) + fingerprint(keywords)).hexdigest()
        path = cacheDirectory / f"{function.__qualname__}-{key[:24]}.pickle"
        if path.exists():
            return pickle.loads(path.read_bytes())
        result = function(*arguments, **keywords)
        cacheDirectory.mkdir(parents=True, exist_ok=True)
        path.write_bytes(pickle.dumps(result))
        return result
    return wrapper


@cached
def timedPlan(plannerName, probability, telescope, *arguments):
    """One plan of tilingUtils (plannerName is "tilepyPlan", "slewAwarePlan" or "rasterPlan"), cached, with the wall time it took to compute.

    Inputs: the map (probability per pixel), the Telescope, and the planner's remaining positional arguments (budget in s, candidate grid resolution).
    Output: (centres, time at the end of each exposure in s, probability added by each tile, compute time in s). A result read from the cache carries the
    compute time of the run that made it.
    """
    import time
    import tilingUtils
    import tspUtils
    # Compile the numba functions first, so the time measures the plan, not the compilation (a few seconds on the first call of a session).
    tinyMatrix = np.ones((5, 5)) - np.eye(5)
    tspUtils.solve(tinyMatrix, 10)
    tspUtils.latencySearch(tinyMatrix, np.ones(5), np.arange(5), 1.0)
    start = time.perf_counter()
    result = getattr(tilingUtils, plannerName)(probability, telescope, *arguments)
    return result + (time.perf_counter() - start,)
