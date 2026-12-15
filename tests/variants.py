"""Check opt-in components with stock assembly, native fallbacks and tile boundaries."""
from pathlib import Path
import sys
import numpy as np
import Sofa, Sofa.Simulation
from Sofa import SofaLinearSystem
from compare import require

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "examples"))
from cantilever import build


def sample(library, length, width, method, threads=None, stable=False):
    root = Sofa.Core.Node("root")
    fast = threads is not None
    build(root, library if fast or stable else None, length=length, width=width,
          fast_fem=fast, threads=threads, stable=stable, checked=False)
    field = next(o for o in root.objects if o.getClassName() in ("FastFEM", "TetrahedronFEMForceField"))
    field.method.value = method
    if stable:
        root.solver.checkResidual.value = True
    Sofa.Simulation.init(root)
    result = []
    try:
        require(root.system.getClassName() == "MatrixLinearSystem", "Stock system expected")
        for _ in range(6):
            Sofa.Simulation.animate(root, root.dt.value)
            a = root.system.A().tocsr()
            x, v = root.dofs.position.array(), root.dofs.velocity.array()
            require(np.isfinite(x).all() and np.isfinite(v).all() and np.isfinite(a.data).all(), "Nonfinite")
            result.append((x.copy(), v.copy(), a.indptr.tobytes(), a.indices.tobytes(), a.data.tobytes()))
            if stable:
                require(0 <= root.solver.lastResidual.value < 1e-10, "Unacceptable residual")
        return result
    finally:
        Sofa.Simulation.unload(root)


def test(library):
    # 12 elements take the small fallback, 1080 require a second tile.
    for length, width, method, threads in [(2,1,"large",4), (8,2,"large",1),
                                            (8,2,"small",2), (20,3,"large",4)]:
        ref = sample(library, length, width, method)
        test = sample(library, length, width, method, threads)
        for a,b in zip(ref, test):
            require(a[2:] == b[2:] and all(a[i].tobytes() == b[i].tobytes() for i in (0,1)),
                    "FastFEM mismatch")
        print("Matched", length, width, method, threads, flush=True)
    for threads in (None, 4):
        test = sample(library, length, width, method, threads, stable=True)
        for a,b in zip(ref, test):
            require(a[2:4] == b[2:4] and np.max(np.abs(a[0]-b[0])) < 1e-9 and
                    np.max(np.abs(a[1]-b[1])) < 1e-8, "Structural LDLT mismatch")
        print("StablePatternSolver passed with threads", threads, flush=True)


if __name__ == "__main__":
    test(Path(sys.argv[1]).resolve())
