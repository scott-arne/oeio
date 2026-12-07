include(FetchContent)

FetchContent_Declare(
    googletest
    GIT_REPOSITORY https://github.com/google/googletest.git
    GIT_TAG v1.15.2
    GIT_SHALLOW TRUE
)
FetchContent_MakeAvailable(googletest)

add_executable(oeio_tests
    test_registry.cpp
    test_extension_matching.cpp
    test_oechem_handler.cpp
    test_cube_handler.cpp
    test_fchk_handler.cpp
    test_mmcif_handler.cpp
    test_mol_range.cpp
    test_pipeline.cpp
    test_exceptions.cpp
    test_serialize.cpp
    test_read_status.cpp
    structure/test_structure.cpp
    structure/test_cif_table.cpp
    structure/test_pdb_records_core.cpp
    structure/test_pdb_records_crystal.cpp
    structure/test_pdb_records_entity.cpp
    structure/test_pdb_records_het.cpp
    structure/test_pdb_records_annot.cpp
    structure/test_pdb_records_remark.cpp
    structure/test_pdb_records_fixtures.cpp
    structure/test_mmcif_read.cpp
    structure/test_mmcif_read_meta.cpp
    structure/test_mmcif_write.cpp
    structure/test_oemol_to.cpp
    structure/test_reader_parity.cpp
    structure/test_oemol_from.cpp
    structure/test_roundtrip.cpp
    support/fixtures.cpp
)

target_link_libraries(oeio_tests
    PRIVATE
        oeio
        GTest::gtest_main
)

# OEQuacpac was linked here to work around an earlier shared-build link failure
# (OEAddExplicitHydrogens itself is defined in OEChem). Link its imported
# target, which carries its own dependencies, rather than a machine-specific
# dylib path.
if(TARGET OpenEye::OEQuacpac)
    target_link_libraries(oeio_tests PRIVATE OpenEye::OEQuacpac)
endif()

target_include_directories(oeio_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
# The mmCIF writer tests parse written text with gemmi directly (spec 9.4
# item 3) and include the internal carrier table, which uses gemmi types.
target_include_directories(oeio_tests PRIVATE ${gemmi_SOURCE_DIR}/include)

target_compile_definitions(oeio_tests PRIVATE
    OEIO_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/../data")

include(GoogleTest)
gtest_discover_tests(oeio_tests)
