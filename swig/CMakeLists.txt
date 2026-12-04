include(OpenEyeSWIG)

# Where the oeio_python target copies the module (_oeio, oeio.py and
# _build_info.py). The default is the package directory that the shared
# development build and editable installs use; scripts/test_static.sh points
# a static build at its own directory so it never overwrites that build.
set(OEIO_PYTHON_OUTPUT_DIR "${CMAKE_SOURCE_DIR}/python/oeio" CACHE PATH
    "Directory the oeio_python target copies the Python module into")

openeye_add_swig_module(
    NAME oeio
    SWIG_FILE oeio.i
    LINK_LIBS oeio
    PYTHON_OUTPUT_DIR ${OEIO_PYTHON_OUTPUT_DIR}
    STABLE_ABI ${OEIO_USE_STABLE_ABI}
    SWIG_FLAGS "-doxygen"
    EXPECTED_LIB_VARS
        OECHEM_LIBRARY OESYSTEM_LIBRARY OEPLATFORM_LIBRARY
        OEMATH_LIBRARY OEZSTD_LIBRARY
    INIT_PY ${CMAKE_SOURCE_DIR}/python/oeio/__init__.py
)
