"""A clamped elastic cantilever under gravity, with no external mesh files."""
import os
import SofaRuntime


def mesh(kind, length, width):
    """Structured cells along x. Triangles form an in-plane strip in the xy plane."""
    depth = 0 if kind == "triangle" else width
    def vertex(x, y, z):
        return (x * (width + 1) + y) * (depth + 1) + z

    points = [[x / length, 0.2 * y / width, 0.2 * z / width]
              for x in range(length + 1) for y in range(width + 1) for z in range(depth + 1)]
    cells = []
    for x in range(length):
        for y in range(width):
            for z in range(max(depth, 1)):
                corners = [vertex(x + dx, y + dy, z + dz)
                           for dz in range(2 if depth else 1)
                           for dx, dy in ((0, 0), (1, 0), (1, 1), (0, 1))]
                if kind == "hexa":
                    cells.append(corners)
                elif kind == "tetra":
                    # Six tetrahedra around the body diagonal, with conforming shared faces.
                    for a, b in ((1, 2), (2, 3), (3, 7), (7, 4), (4, 5), (5, 1)):
                        cells.append([corners[i] for i in (0, a, b, 6)])
                else:
                    cells.extend([corners[:3], [corners[i] for i in (0, 2, 3)]])
    return points, cells, list(range(vertex(1, 0, 0)))


def build(root, library, kind="tetra", length=16, width=3, constant=False,
          stable=False, fast_fem=False, threads=4, checked=True, shuffle_seed=None, **options):
    """Pass library=None for a native MatrixLinearSystem baseline."""
    names = {"tetra": ("tetrahedra", "TetrahedronFEMForceField"),
             "hexa": ("hexahedra", "HexahedronFEMForceField"),
             "triangle": ("triangles", "TriangleFEMForceField")}
    field, force = names[kind]
    if fast_fem and kind != "tetra":
        raise ValueError("FastFEM only accepts tetrahedra")
    if (fast_fem or stable) and not library:
        raise ValueError("Supply the plugin path to use its components")
    points, cells, fixed = mesh(kind, length, width)
    if shuffle_seed is not None:
        # Test fixture only. Change vertex IDs consistently across every arm.
        import numpy as np
        order = np.random.default_rng(shuffle_seed).permutation(len(points))
        inverse = np.argsort(order)
        points = [points[i] for i in order]
        cells = inverse[cells].tolist()
        fixed = inverse[fixed].tolist()
    root.dt.value = 0.002
    root.gravity.value = [0.0, -9.81, 0.0]
    for component in ("LinearSystem", "LinearSolver.Direct", "ODESolver.Backward", "Mass",
                      "Constraint.Projective", "StateContainer", "Topology.Container.Constant",
                      "SolidMechanics.FEM.Elastic"):
        root.addObject("RequiredPlugin", name="Sofa.Component." + component)
    root.addObject("DefaultAnimationLoop")
    root.addObject("EulerImplicitSolver", rayleighStiffness=0.01, rayleighMass=0.1)
    if library:
        if not SofaRuntime.importPlugin(str(library)):
            raise RuntimeError("Failed to load SofaSpeedupTools")
    if library and checked:
        root.addObject("CheckedMatrixLinearSystem", name="system", **options)
    else:
        root.addObject("ConstantSparsityPatternSystem" if constant else "MatrixLinearSystem",
                       name="system", template="CompressedRowSparseMatrixd", **options)
    if stable:
        root.addObject("StablePatternSolver", name="solver", linearSystem="@system")
    else:
        root.addObject("EigenSimplicialLDLT", name="solver", template="CompressedRowSparseMatrixd", linearSystem="@system")
    root.addObject("MeshTopology", name="mesh", position=points, **{field: cells})
    root.addObject("MechanicalObject", name="dofs", template="Vec3d", position=points)
    root.addObject("UniformMass", totalMass=1.0)
    root.addObject("FastFEM" if fast_fem else force, method="large", youngModulus=2e5,
                   poissonRatio=0.3, **({"threads": threads} if fast_fem else {}))
    root.addObject("FixedProjectiveConstraint", indices=fixed)
    return root


def createScene(root):
    return build(root, os.environ.get("SOFA_SPEEDUP_TOOLS_PLUGIN", "SofaSpeedupTools"))
