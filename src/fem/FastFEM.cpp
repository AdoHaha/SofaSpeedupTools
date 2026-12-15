// Adapted from SOFA 25.12 TetrahedronFEMForceField.inl (SOFA contributors,
// LGPL-2.1-or-later). Parallel work ends before any derivative writes.
#include <sofa/component/solidmechanics/fem/elastic/TetrahedronFEMForceField.h>
#include <sofa/core/behavior/BaseLocalForceFieldMatrix.h>
#include <sofa/core/ObjectFactory.h>
#include <omp.h>
#include <algorithm>
#include <vector>

namespace speedup {
using Tetra = sofa::component::solidmechanics::fem::elastic::TetrahedronFEMForceField<sofa::defaulttype::Vec3Types>;
class FastFEM final : public Tetra
{
public:
    SOFA_CLASS(FastFEM, Tetra);
    static std::string GetCustomTemplateName() { return "Vec3d"; }
    sofa::Data<unsigned> threads;
    FastFEM() : threads(initData(&threads, 4u, "threads", "Maximum workers per stiffness build, 0 or 1 for native")) {}

    void buildStiffnessMatrix(sofa::core::behavior::StiffnessMatrix* matrix) override
    {
        const auto count = _indexedElements->size();
        const auto workers = std::min(threads.getValue(), unsigned(omp_get_num_procs()));
        if (count < 64 || workers < 2 || omp_in_parallel())
            return Tetra::buildStiffnessMatrix(matrix);

        Transformation identity;
        identity.identity();
        auto dfdx = matrix->getForceDerivativeIn(this->mstate).withRespectToPositionsIn(this->mstate);
        // Cap the temporary storage at 1.125 MiB per field, including large meshes.
        constexpr size_t tile = 1024;
        scratch.resize(std::min<size_t>(tile, count));
        for (size_t first = 0; first < count; first += tile)
        {
            const int size = int(std::min<size_t>(count-first, tile));
            // SOFA's element kernel uses only argument values and stack temporaries.
            #pragma omp parallel for schedule(static) num_threads(workers)
            for (int k = 0; k < size; ++k)
            {
                StiffnessMatrix local;
                const size_t id = first + k;
                const auto& rotation = method == SMALL ? identity : rotations[id];
                computeStiffnessMatrix(local, scratch[k], materialsStiffnesses[id],
                                       strainDisplacements[id], rotation);
            }
            // Preserve element, row and column order even for shared vertices.
            sofa::type::Mat<3,3,Real> block(sofa::type::NOINIT);
            for (int k = 0; k < size; ++k)
            {
                const auto& vertices = (*_indexedElements)[first+k];
                for (int i = 0; i < 4; ++i)
                    for (int j = 0; j < 4; ++j)
                    {
                        scratch[k].getsub(3*i, 3*j, block);
                        dfdx(3*vertices[i], 3*vertices[j]) += -block;
                    }
            }
        }
    }
private:
    std::vector<StiffnessMatrix> scratch;
};
}

void registerFastFEM(sofa::core::ObjectFactory* factory)
{
    factory->registerObjects(sofa::core::ObjectRegistrationData(
        "TetrahedronFEMForceField with parallel local stiffness and ordered assembly")
        .add<speedup::FastFEM>());
}
