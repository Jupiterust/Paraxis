"""Refuse implicit physical reconstruction of the legacy REST frame."""
import ast
import hashlib
import types

import numpy as np

from bottom_meter import Denied

ORIGINAL = ast.parse("geom.leg_frame(geom.geometry(geom.BASE, STANCE, SC))", mode="eval").body


def checked_ankle_source(path, expected_source_sha, rest, expected_rest_sha):
    """Build a guarded in-memory source after registering both original inputs.

    The caller must provide a separately verified immutable reference array.
    No import, geometry, fallback, or modification of the archival module.
    """
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest().upper() != expected_source_sha:
        raise Denied("ankle source fingerprint mismatch")
    if rest is None or not expected_rest_sha:
        raise Denied("immutable REST reference unavailable")
    array = np.asarray(rest, dtype="<f8")
    if (array.shape != (2, 3, 3) or not np.isfinite(array).all() or
            hashlib.sha256(array.tobytes(order="C")).hexdigest().upper() != expected_rest_sha or
            not np.allclose(array @ array.transpose(0, 2, 1), np.eye(3), atol=1e-11, rtol=0.) or
            not np.allclose(np.linalg.det(array), 1., atol=1e-11, rtol=0.)):
        raise Denied("frozen REST fingerprint or rotation invalid")
    tree = ast.parse(raw, filename=str(path))
    assignments = [node for node in tree.body if isinstance(node, ast.Assign)
                   and any(isinstance(t, ast.Name) and t.id == "REST" for t in node.targets)]
    if (len(assignments) != 1 or len(assignments[0].targets) != 1 or
            ast.dump(assignments[0].value) != ast.dump(ORIGINAL)):
        raise Denied("unreviewed REST assignment")
    assignments[0].value = ast.copy_location(ast.Name(id="_verified_rest_array", ctx=ast.Load()),
                                             assignments[0].value)
    compiled = compile(ast.fix_missing_locations(tree), str(path), "exec")
    return compiled, array.copy()


def synthetic_check():
    from pathlib import Path
    from tempfile import TemporaryDirectory

    def never(*args, **kwargs):
        raise AssertionError("import-time physical geometry started")

    with TemporaryDirectory() as directory:
        path = Path(directory) / "ankle.py"
        path.write_bytes(b"REST = geom.leg_frame(geom.geometry(geom.BASE, STANCE, SC))\n")
        source_sha = hashlib.sha256(path.read_bytes()).hexdigest().upper()
        frozen = np.array([np.eye(3), np.eye(3)], dtype="<f8")
        rest_sha = hashlib.sha256(frozen.tobytes()).hexdigest().upper()
        for payload in ((None, rest_sha), (frozen, "incorrect")):
            try:
                checked_ankle_source(path, source_sha, *payload)
            except Denied:
                continue
            raise AssertionError("unverified startup frame accepted")
        code, frame = checked_ankle_source(path, source_sha, frozen, rest_sha)
        scope = dict(_verified_rest_array=frame, geom=types.SimpleNamespace(geometry=never, BASE=None),
                     STANCE=None, SC=None)
        exec(code, scope)
        assert np.array_equal(scope["REST"], frozen)
    return True
