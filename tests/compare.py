"""Fresh SOFA processes for matrix/state equivalence, then uninstrumented timing pairs."""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import sys
import time

SCENES = {"tetra": (16, 3), "hexa": (20, 4), "triangle": (48, 10)}
COUNTERS = ("reusedBlocks", "learnedBlocks", "fallbackBlocks")


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def worker(args):
    import numpy as np
    import Sofa, Sofa.Simulation
    from Sofa import SofaLinearSystem  # Register the system.A() binding.
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "examples"))
    import cantilever

    root = Sofa.Core.Node("root")
    candidate = args.mode not in ("native", "constant")
    options = {"bounded": {"maxCachedBlocks": 1}, "off": {"maxCachedBlocks": 0},
               "range": {"checkIndices": True}}.get(args.mode, {})
    length, width = SCENES[args.kind]
    cantilever.build(root, args.library if candidate else None, args.kind, length, width,
                     constant=args.mode == "constant", **options)
    if candidate:
        # Verify the loaded module identity independently of its filename.
        import ctypes
        plugin = ctypes.CDLL(str(args.library))
        plugin.getModuleName.restype = ctypes.c_char_p
        require(plugin.getModuleName() == b"SofaSpeedupTools", "Wrong plugin identity")
    if args.mapped:
        # A separate, mapped spring adds a real projected contribution. Its
        # own writer must stay native while the parent's FEM blocks accelerate.
        root.addObject("RequiredPlugin", name="Sofa.Component.Mapping.Linear")
        root.addObject("RequiredPlugin", name="Sofa.Component.SolidMechanics.Spring")
        child = root.addChild("tip")
        child.addObject("MechanicalObject", template="Vec3d", name="point", position=[root.dofs.position.array()[-1].tolist()])
        child.addObject("SubsetMapping", input="@../dofs", output="@point",
                        indices=[len(root.dofs.position.array()) - 1])
        child.addObject("RestShapeSpringsForceField", points=[0], stiffness=[50.0])
    Sofa.Simulation.init(root)
    try:
        initial = root.dofs.position.array().copy()
        fixed = initial[:, 0] == 0
        dt = root.dt.value
        system = root.system
        system_name = system.getClassName()
        expected = "CheckedMatrixLinearSystem" if candidate else (
            "ConstantSparsityPatternSystem" if args.mode == "constant" else "MatrixLinearSystem")
        require(system_name == expected, system_name)
        matrix_hashes, state_hashes, counters = [], [], []

        def state_hash():
            x, v = root.dofs.position.array(), root.dofs.velocity.array()
            require(np.isfinite(x).all() and np.isfinite(v).all(), "Nonfinite state")
            require(np.array_equal(x[fixed], initial[fixed]), "Clamp moved")
            return hashlib.sha256(x.tobytes() + v.tobytes()).hexdigest()

        def counts():
            return [int(system.findData(k).value) for k in COUNTERS]

        if args.audit:
            for _ in range(args.steps):
                Sofa.Simulation.animate(root, dt)
                state_hashes.append(state_hash())
                matrix = system.A().tocsr()
                require(matrix.shape == (initial.size, initial.size) and matrix.nnz > 0, "Empty matrix")
                require(np.isfinite(matrix.data).all(), "Nonfinite matrix")
                h = hashlib.sha256()
                for array in (matrix.indptr, matrix.indices, matrix.data):
                    h.update(str((array.shape, array.dtype)).encode())
                    h.update(array.tobytes())
                matrix_hashes.append(h.hexdigest())
                if candidate:
                    counters.append(counts())
            elapsed = None
        else:
            # Exclude first fill, hint discovery and initialization from both arms.
            for _ in range(args.warmup):
                Sofa.Simulation.animate(root, dt)
            start = time.perf_counter()
            for _ in range(args.steps):
                Sofa.Simulation.animate(root, dt)
            elapsed = time.perf_counter() - start
            state_hashes.append(state_hash())
            if candidate:
                counters.append(counts())
        delta = float(root.dofs.position.array()[-1, 1] - initial[-1, 1])
        require(delta < -1e-6, "Expected gravity-driven motion")
        if candidate:
            reused, learned, fallback = counters[-1]
            if args.mode == "checked":
                require(reused > 0 and not learned and not fallback, "Expected reuse")
            if args.mode == "bounded":
                require(reused == 1 and fallback > 0, "Hint limit inactive")
            if args.mode == "off":
                require(not reused and not learned and fallback > 0, "Disabled path not exercised")
            if args.mode == "range":
                require(not any(counters[-1]), "Range checking was bypassed")
        result = dict(kind=args.kind, mode=args.mode, component=system_name, nodes=len(initial), mapped=args.mapped,
                      dt=dt, steps=args.steps, warmup=0 if args.audit else args.warmup,
                      timed_s=elapsed, tip_y_change=delta, counts=counters,
                      systems=matrix_hashes, states=state_hashes)
        args.worker.write_text(json.dumps(result, indent=2))
    finally:
        Sofa.Simulation.unload(root)


def compare(args):
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    library = args.library.resolve()
    digest = hashlib.sha256(library.read_bytes()).hexdigest()
    results = dict(library=library.name, sha256=digest, platform=platform.platform(),
                   python=platform.python_version(), scenes={})

    def run(kind, mode, label, audit=False):
        stem = out / f"{kind}_{label}_{mode}"
        output = stem.with_suffix(".json")
        cmd = [sys.executable, Path(__file__).resolve(), str(library), str(out), "--worker", output,
               "--kind", kind, "--mode", mode, "--steps", str(args.steps if not audit else args.audit_steps),
               "--warmup", str(args.warmup)]
        if audit:
            cmd.append("--audit")
        if args.mapped:
            cmd.append("--mapped")
        log = stem.with_suffix(".log")
        with log.open("w") as stream:
            code = subprocess.run(cmd, stdout=stream, stderr=subprocess.STDOUT).returncode
        require(not code and output.exists() and "[ERROR]" not in log.read_text(errors="replace"),
                f"Inspect {log}")
        return json.loads(output.read_text())

    def save():
        (out / "results.json").write_text(json.dumps(results, indent=2) + "\n")

    for kind in args.scenes:
        control = run(kind, "native", "audit", True)
        modes = ["checked", "off", "bounded", "range"]
        if args.constant:
            modes.append("constant")
        entry = dict(nodes=control["nodes"], audit_steps=control["steps"], mapped=args.mapped,
                     exact={}, timings={})
        results["scenes"][kind] = entry
        for mode in modes:
            test = run(kind, mode, "audit", True)
            entry["exact"][mode] = {key: control[key] == test[key] for key in ("systems", "states")}
            if mode == "checked":
                entry["counts"] = test["counts"][:3]
            save()
            require(all(entry["exact"][mode].values()), f"{kind} {mode} audit mismatch")
        print(kind, "audit passed", entry["counts"], flush=True)
        for mode in (["checked", "constant"] if args.constant else ["checked"]):
            pairs = []
            for index in range(args.pairs):
                order = ["native", mode] if index % 2 == 0 else [mode, "native"]
                rows = {k: run(kind, k, f"{mode}{index}") for k in order}
                require(rows["native"]["states"] == rows[mode]["states"], "Timed trajectory endpoint changed")
                times = [rows[k]["timed_s"] for k in ("native", mode)]
                pairs.append(times)
            if pairs:
                a, b = map(sum, zip(*pairs))
                entry["timings"][mode] = dict(pairs_s=pairs, steps=args.steps, warmup=args.warmup,
                    speedup=a/b, saved_pct=100*(1-b/a))
                print(kind, mode, f"{a/b:.3f}x", flush=True)
            save()
    require(digest == hashlib.sha256(library.read_bytes()).hexdigest(), "Binary changed during tests")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--steps", type=int, default=80)
    parser.add_argument("--warmup", type=int, default=8)
    parser.add_argument("--audit-steps", type=int, default=24)
    parser.add_argument("--pairs", type=int, default=4)
    parser.add_argument("--constant", action="store_true", help="Also test SOFA's fixed-pattern system")
    parser.add_argument("--mapped", action="store_true", help="Add a mapped spring at the beam tip")
    parser.add_argument("--scenes", choices=SCENES, nargs="+", default=list(SCENES))
    parser.add_argument("--worker", type=Path, help=argparse.SUPPRESS)
    parser.add_argument("--audit", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("--kind", help=argparse.SUPPRESS)
    parser.add_argument("--mode", help=argparse.SUPPRESS)
    args = parser.parse_args()
    require(args.steps >= 3 and args.audit_steps >= 3 and args.warmup >= 0 and args.pairs >= 0,
            "Use at least three steps and nonnegative warmup and pairs")
    if args.worker:
        worker(args)
    else:
        compare(args)
