cmake_minimum_required(VERSION 3.22)
project(SofaSpeedupTools VERSION 0.4.0 LANGUAGES CXX)

find_package(Sofa.Component.LinearSystem 25.12.00 EXACT REQUIRED)
find_package(Sofa.Component.LinearSolver.Direct 25.12.00 EXACT REQUIRED)
find_package(Sofa.Component.SolidMechanics.FEM.Elastic 25.12.00 EXACT REQUIRED)
find_package(OpenMP REQUIRED COMPONENTS CXX)
include(GNUInstallDirs)
include(CTest)

function(configure_assembly target)
    target_compile_features(${target} PRIVATE cxx_std_20)
    target_link_libraries(${target} PRIVATE Sofa.Component.LinearSystem)
    if(MSVC)
        target_compile_options(${target} PRIVATE /fp:strict)
    else()
        target_compile_options(${target} PRIVATE -fno-fast-math -ffp-contract=off)
    endif()
    if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_CXX_COMPILER_VERSION VERSION_GREATER_EQUAL 9)
        # SOFA registration and diagnostics store __FILE__ in the shared library.
        target_compile_options(${target} PRIVATE
            "-ffile-prefix-map=${CMAKE_CURRENT_SOURCE_DIR}=SofaSpeedupTools")
        if(SOFA_ROOT)
            target_compile_options(${target} PRIVATE "-ffile-prefix-map=${SOFA_ROOT}=SOFA")
        endif()
    endif()
endfunction()

add_library(SofaSpeedupTools SHARED
    src/Plugin.cpp
    src/solver/StablePatternSolver.cpp
    src/fem/FastFEM.cpp
    src/assembly/CheckedMatrixLinearSystem.h
    src/assembly/CheckedAccumulator.h)
configure_assembly(SofaSpeedupTools)
target_link_libraries(SofaSpeedupTools PRIVATE Sofa.Component.LinearSolver.Direct
    Sofa.Component.SolidMechanics.FEM.Elastic OpenMP::OpenMP_CXX)
install(FILES tools/PerformanceProfiler.py DESTINATION ${CMAKE_INSTALL_DATADIR}/SofaSpeedupTools/tools)
target_compile_definitions(SofaSpeedupTools PRIVATE
    SPEEDUP_TOOLS_NAME="${PROJECT_NAME}" SPEEDUP_TOOLS_VERSION="${PROJECT_VERSION}")
set_target_properties(SofaSpeedupTools PROPERTIES CXX_VISIBILITY_PRESET hidden
    VISIBILITY_INLINES_HIDDEN YES)
install(TARGETS SofaSpeedupTools LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
install(DIRECTORY examples/ DESTINATION ${CMAKE_INSTALL_DATADIR}/SofaSpeedupTools/examples
    FILES_MATCHING PATTERN "*.py" PATTERN "*.scn")

if(BUILD_TESTING)
    add_executable(checked_assembly_test tests/Accumulator.cpp)
    target_include_directories(checked_assembly_test PRIVATE src/assembly)
    configure_assembly(checked_assembly_test)
    add_test(NAME ordered_assembly COMMAND checked_assembly_test)
    add_executable(pattern_test tests/Pattern.cpp)
    target_include_directories(pattern_test PRIVATE src/solver)
    configure_assembly(pattern_test)
    target_link_libraries(pattern_test PRIVATE Sofa.Component.LinearSolver.Direct)
    add_test(NAME structural_pattern COMMAND pattern_test)
    add_executable(band_test tests/Band.cpp)
    target_include_directories(band_test PRIVATE src/solver)
    configure_assembly(band_test)
    add_test(NAME band_cholesky COMMAND band_test)
    add_executable(ordering_test tests/Ordering.cpp)
    target_include_directories(ordering_test PRIVATE src/solver)
    configure_assembly(ordering_test)
    add_test(NAME band_ordering COMMAND ordering_test)
endif()
