// The toolkit registers opt-in components. No scene objects are replaced on load.
#include "assembly/CheckedMatrixLinearSystem.h"

void registerStablePatternSolver(sofa::core::ObjectFactory*);
void registerFastFEM(sofa::core::ObjectFactory*);

extern "C" {
SOFA_EXPORT_DYNAMIC_LIBRARY void initExternalModule() {}
SOFA_EXPORT_DYNAMIC_LIBRARY const char* getModuleName() { return SPEEDUP_TOOLS_NAME; }
SOFA_EXPORT_DYNAMIC_LIBRARY const char* getModuleVersion() { return SPEEDUP_TOOLS_VERSION; }
SOFA_EXPORT_DYNAMIC_LIBRARY const char* getModuleDescription() { return "Checked assembly, structural LDLT and parallel tetrahedral stiffness"; }
SOFA_EXPORT_DYNAMIC_LIBRARY void registerObjects(sofa::core::ObjectFactory* factory)
{
    factory->registerObjects(sofa::core::ObjectRegistrationData(
        "MatrixLinearSystem with revalidated 3x3 stiffness destinations")
        .add<checked_assembly::CheckedMatrixLinearSystem>());
    registerStablePatternSolver(factory);
    registerFastFEM(factory);
}
}
