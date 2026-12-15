"""Profile an initialized SofaPython3 scene in place. Does advance simulation time."""
from collections import Counter
import hashlib
import re
import time


def _collect(record, totals, calls, name=""):
    """Read SOFA's inclusive scopes. Parent and child durations overlap."""
    if isinstance(record, list):
        for part in record:
            _collect(part, totals, calls, name)
    elif isinstance(record, dict):
        if "end_time" in record and "start_time" in record:
            key = re.sub(r"^buildStiffness\d+$", "buildStiffness", name)
            totals[key] += record["end_time"] - record["start_time"]
            calls[key] += 1
        for key, part in record.items():
            if isinstance(part, (dict, list)):
                _collect(part, totals, calls, key)


def _patterns(system):
    # Only mutate a copy, after the timing interval.
    def signature(a):
        digest = hashlib.sha256(str(a.shape).encode())
        digest.update(a.indptr.tobytes())
        digest.update(a.indices.tobytes())
        return digest.digest()
    a = system.A().tocsr(copy=True)
    stored = signature(a)
    a.eliminate_zeros()
    return stored, signature(a)


def _half_width(system):
    import numpy as np
    a = system.A().tocsr(copy=True)
    if not a.nnz or a.shape[0] != a.shape[1]:
        return None
    rows = np.repeat(np.arange(a.shape[0]), np.diff(a.indptr))
    return int(np.max(np.abs(rows-a.indices)))


def _components(root):
    stack, seen = [root], set()
    while stack:
        node = stack.pop()
        if node.getPathName() in seen:
            continue
        seen.add(node.getPathName())
        for obj in node.objects:
            yield obj
        stack.extend(node.children)


class PerformanceProfiler:
    """Suggest opt-in trials for an assembled system. Never rewrites a scene."""

    def measure(self, root, steps=32, warmup=8, system=None):
        import Sofa.Simulation
        import SofaRuntime
        if steps < 2 or warmup < 0:
            raise ValueError("Use at least two samples and nonnegative warmup")
        if system is not None:
            from Sofa import SofaLinearSystem  # Register A() on SOFA matrix systems.
        objects = list(_components(root))
        components = [(o.getClassName(), o.getTemplateName()) for o in objects]
        classes = Counter(k for k, _ in components)
        totals, calls = Counter(), Counter()
        changes = [0, 0]
        previous = None
        timer = SofaRuntime.Timer
        label = "SofaSpeedupToolsProfile"
        for _ in range(warmup):
            Sofa.Simulation.animate(root, root.dt.value)
        timer.setEnabled(label, True)
        timer.setInterval(label, 1000000000)
        wall = 0.
        try:
            for _ in range(steps):
                timer.begin(label)
                try:
                    start = time.perf_counter_ns()
                    Sofa.Simulation.animate(root, root.dt.value)
                    wall += (time.perf_counter_ns()-start)*1e-6
                finally:
                    timer.end(label)
                _collect(timer.getRecords(label), totals, calls)
                if system is not None:
                    current = _patterns(system)
                    if previous is not None:
                        for k in range(2):
                            changes[k] += int(previous[k] != current[k])
                    previous = current
        finally:
            timer.setEnabled(label, False)

        if not calls:
            raise RuntimeError("No SOFA timer records available")
        scopes = ("buildStiffness", "MBKSolve", "patternAnalysis", "factorization", "bandOrdering",
                  "copyMatrixData", "ComputeForce", "collision")
        report = dict(steps=steps, warmup=warmup, animation_ms=wall/steps,
                      inclusive_ms={k: totals[k]/steps for k in scopes},
                      percent={k: 100*totals[k]/wall for k in scopes},
                      pattern_analyses=calls["patternAnalysis"],
                      stored_changes=changes[0] if previous else None,
                      filtered_changes=changes[1] if previous else None,
                      components=sorted(classes), trials=[], cautions=[])
        trials, cautions = report["trials"], report["cautions"]
        width = _half_width(system) if previous and not changes[0] else None
        report["half_bandwidth"] = width
        # A conservative screen for optional SPD paths. Width alone cannot
        # predict whether a graph admits a narrow ordering.
        if (width is not None and width > 0 and totals["factorization"] >= wall*.30
                and calls["MBKSolve"] == steps and classes["StablePatternSolver"] == 1
                and not classes["EigenSimplicialLDLT"]):
            solver = next(o for o in objects if o.getClassName() == "StablePatternSolver")
            setting = solver.findData("maxHalfBandwidth")
            if (width <= 128 and setting is not None and setting.value == 0 and
                    (width+4)*system.A().shape[0]*8 <= 64*1024*1024):
                trials.append(f"StablePatternSolver(maxHalfBandwidth={width})")
                cautions.append("Confirm positive definiteness and check residuals before using band Cholesky.")
            if width > 128 and setting is not None and setting.value < width and hasattr(solver, "reorderBand"):
                if not solver.reorderBand.value:
                    trials.append("StablePatternSolver(maxHalfBandwidth=128, reorderBand=True)")
                    cautions.append("For SPD systems, check selectedHalfBandwidth, bandFallbacks and residuals.")
                elif solver.bandFallbacks.value:
                    cautions.append("Band trials have fallen back to Eigen. Check width, storage and pivots.")
        if totals["buildStiffness"] >= wall*.20:
            if ("MatrixLinearSystem", "CompressedRowSparseMatrixd") in components:
                trials.append("CheckedMatrixLinearSystem")
            if ("TetrahedronFEMForceField", "Vec3d") in components:
                trials.append("FastFEM")
        if totals["patternAnalysis"] >= wall*.05 and calls["patternAnalysis"] >= 2:
            if previous is None:
                cautions.append("Supply the assembled system to check for explicit zero crossings.")
            elif changes[0]:
                cautions.append("Stored structure changed. Expect fresh symbolic analyses.")
            elif (changes[1] and ("EigenSimplicialLDLT", "CompressedRowSparseMatrixd") in components
                  and classes["EigenSimplicialLDLT"] == 1 and not classes["StablePatternSolver"]):
                trials.append("StablePatternSolver")
        if calls["MBKSolve"] > steps:
            cautions.append("Multiple solves per step. Check component ownership before applying trials.")
        return report
