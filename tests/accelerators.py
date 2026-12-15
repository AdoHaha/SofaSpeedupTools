"""Compare the two accelerators to checked assembly and fully native scenes."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time

import numpy as np
from compare import SCENES, require


def digest(*arrays):
    h = hashlib.sha256()
    for a in arrays:
        h.update(a.tobytes())
    return h.hexdigest()


def worker(args):
    import Sofa, Sofa.Simulation
    from Sofa import SofaLinearSystem
    base = Path(__file__).resolve().parents[1]
    sys.path[:0] = [str(base / "examples"), str(base / "tools")]
    from cantilever import build
    from PerformanceProfiler import PerformanceProfiler
    kind, mode, action = args.worker
    stable = mode in ("stable", "band", "fast_band", "reordered_band")
    fast = mode in ("fast", "fast_band") or (args.shuffle is not None and kind=="tetra" and stable)
    root = Sofa.Core.Node("root")
    build(root, None if mode == "native" else args.library, kind, *SCENES[kind],
          stable=stable, fast_fem=fast, shuffle_seed=args.shuffle)
    if stable:
        root.solver.checkResidual.value = action == "audit"
        if mode.endswith("band") or args.shuffle is not None:
            root.solver.maxHalfBandwidth.value = 128
        if mode == "reordered_band":
            root.solver.reorderBand.value = True
    Sofa.Simulation.init(root)
    try:
        dt = root.dt.value
        x0 = root.dofs.position.array().copy()
        fixed = x0[:, 0] == 0
        result = dict(kind=kind, mode=mode)
        if action == "profile":
            result.update(PerformanceProfiler().measure(root, steps=args.steps, system=root.system))
        else:
            states, matrices, structure, residuals = [], [], [], []
            def capture():
                x, v = root.dofs.position.array(), root.dofs.velocity.array()
                require(np.isfinite(x).all() and np.isfinite(v).all(), "Nonfinite state")
                require(np.array_equal(x[fixed], x0[fixed]), "Clamp moved")
                states.append(np.stack([x, v]))
            if action == "audit":
                for _ in range(args.steps):
                    Sofa.Simulation.animate(root, dt)
                    capture()
                    a = root.system.A().tocsr()
                    require(a.nnz and a.shape == (x0.size, x0.size) and np.isfinite(a.data).all(), "Bad matrix")
                    structure.append(digest(a.indptr, a.indices))
                    matrices.append(digest(a.data))
                    if stable:
                        residuals.append(root.solver.lastResidual.value)
                result.update(matrices=matrices, structure=structure, residuals=residuals)
            else:
                for _ in range(8):
                    Sofa.Simulation.animate(root, dt)
                start = time.perf_counter()
                for _ in range(args.steps):
                    Sofa.Simulation.animate(root, dt)
                result["ms"] = (time.perf_counter()-start)*1000/args.steps
                capture()
            tip = int(np.argmax(x0[:,0]))
            require(states[-1][0,tip,1] < x0[tip,1]-1e-6, "Expected deflection")
            np.save(args.output.with_suffix(".npy"), np.stack(states))
        if stable:
            result.update(analyses=root.solver.symbolicAnalyses.value,
                          factors=root.solver.factorizations.value,
                          band_factors=root.solver.bandFactorizations.value,
                          fallbacks=root.solver.bandFallbacks.value,
                          width=root.solver.halfBandwidth.value,
                          selected=root.solver.selectedHalfBandwidth.value,
                          searches=root.solver.orderingBuilds.value,
                          permuted=root.solver.reorderedFactorizations.value)
            if mode == "reordered_band":
                require(result["searches"] == 1 and result["permuted"] == result["factors"]
                        and result["selected"] < result["width"], "Expected one cached permutation")
            if mode.endswith("band"):
                require(result["analyses"] == 0 and result["fallbacks"] == 0 and
                        result["band_factors"] == result["factors"] ==
                        args.steps + (0 if action == "audit" else 8), "Band route was bypassed")
        args.output.write_text(json.dumps(result, indent=2))
    finally:
        Sofa.Simulation.unload(root)


def compare(args):
    args.output.mkdir(parents=True)
    sha = hashlib.sha256(args.library.read_bytes()).hexdigest()
    results = dict(sha256=sha, steps=args.steps, warmup=8, shuffle=args.shuffle, scenes={})
    for kind in args.scenes:
        modes = ["native", "checked"]
        if kind == "tetra":
            modes.append("fast")
        if kind == "hexa" or args.band:
            modes.append("stable")
        if args.band:
            modes.append("band")
            if kind == "tetra":
                modes.append("fast_band")
        if args.shuffle is not None:
            modes = ["native", "stable", "reordered_band"]
        summary = results["scenes"][kind] = dict(audit={}, profiles={}, timings=[])
        def run(mode, action):
            path = args.output / f"{kind}_{mode}_{action}.json"
            with path.with_suffix(".log").open("w") as log:
                code = subprocess.run([sys.executable, __file__, args.library, path, "--worker",
                                       kind, mode, action, "--steps", str(args.steps),
                                       *(["--shuffle",str(args.shuffle)] if args.shuffle is not None else [])],
                                      stdout=log, stderr=subprocess.STDOUT).returncode
            require(code == 0 and "[ERROR]" not in path.with_suffix(".log").read_text(),
                    f"Inspect {path.with_suffix('.log')}")
            data = json.loads(path.read_text())
            if action == "profile":
                return data
            return data, np.load(path.with_suffix(".npy"))

        def check(mode, ref, test):
            dx, dv = np.max(np.abs(test-ref), axis=(0,2,3))
            require(dx < 1e-9 and dv < 1e-8, f"Trajectory mismatch {dx} {dv}")
            exact = digest(test) == digest(ref)
            require(exact or mode == "stable" or mode.endswith("band"), "Expected bitwise equality")
            return dict(max_position=float(dx), max_velocity=float(dv), states_exact=exact)

        ref, baseline = run("native", "audit")
        for mode in modes[1:]:
            data, test = run(mode, "audit")
            row = summary["audit"][mode] = check(mode, baseline, test)
            require(ref["structure"] == data["structure"], "Stored pattern changed")
            row["matrices_exact"] = ref["matrices"] == data["matrices"]
            require(row["matrices_exact"] or ((mode == "stable" or mode.endswith("band")) and
                    ref["matrices"][0] == data["matrices"][0]), "Wrong matrix")
            if mode == "stable" or mode.endswith("band"):
                require(data["analyses"] == int(mode == "stable") and data["factors"] == args.steps, "Factor counts")
                require(len(data["residuals"]) == args.steps and
                        all(0 <= r < 1e-10 for r in data["residuals"]), "Residual")
                row.update(analyses=data["analyses"], factors=data["factors"],
                           width=data["width"], selected=data["selected"], band_factors=data["band_factors"],
                           searches=data["searches"], permuted=data["permuted"],
                           max_residual=max(data["residuals"]))
            print(kind, mode, row, flush=True)
        for mode in modes:
            profile = summary["profiles"][mode] = run(mode, "profile")
            print(kind, mode, profile["trials"], profile["pattern_analyses"], flush=True)
        for i in range(args.pairs):
            runs = {mode: run(mode, str(i)) for mode in (modes if i%2 == 0 else modes[::-1])}
            for mode in modes[1:]:
                check(mode, runs["native"][1], runs[mode][1])
            summary["timings"].append({mode: runs[mode][0]["ms"] for mode in modes})
        if args.pairs:
            means = {k: sum(row[k] for row in summary["timings"])/args.pairs for k in modes}
            summary.update(mean_ms=means, overall=means["native"]/means[modes[-1]],
                           incremental=means["stable" if args.shuffle is not None else "checked"]/means[modes[-1]])
            if args.band:
                previous = {"hexa":"stable", "tetra":"fast", "triangle":"checked"}[kind]
                summary.update(vs_previous=means[previous]/means[modes[-1]],
                               band_vs_stable=means["stable"]/means["band"])
            print(kind, means, flush=True)
        (args.output/"results.json").write_text(json.dumps(results, indent=2))
    require(sha == hashlib.sha256(args.library.read_bytes()).hexdigest(), "Binary changed")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("library", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--steps", type=int, default=100)
    p.add_argument("--pairs", type=int, default=4)
    p.add_argument("--scenes", nargs="+", choices=list(SCENES), default=["hexa","tetra"])
    variant = p.add_mutually_exclusive_group()
    variant.add_argument("--band", action="store_true", help="Compare natural-order band Cholesky with structural LDLT")
    variant.add_argument("--shuffle", type=int, help="Randomize mesh numbering and test solver reordering with this seed")
    p.add_argument("--worker", nargs=3, help=argparse.SUPPRESS)
    args = p.parse_args()
    require(args.steps >= 3 and args.pairs >= 0, "Invalid steps or pairs")
    args.library = args.library.resolve()
    (worker if args.worker else compare)(args)
