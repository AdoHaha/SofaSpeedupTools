#include "StablePatternSolver.h"

void registerStablePatternSolver(sofa::core::ObjectFactory* factory)
{
    factory->registerObjects(sofa::core::ObjectRegistrationData(
        "Double CRS structural LDLT with optional narrow-band Cholesky")
        .add<speedup::StablePatternSolver>());
}
