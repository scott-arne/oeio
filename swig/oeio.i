// swig/oeio.i
// SWIG interface file for oeio Python bindings
%module _oeio

%{
#include "oeio/oeio.h"
#include <oechem.h>
#include <oegrid.h>
#include <oesystem.h>

using namespace oeio;
%}

// ============================================================================
// Forward declarations for cross-module SWIG type resolution
// ============================================================================
// These enable typemaps for OpenEye types whose definitions live in the
// OpenEye SWIG runtime (v4). Only types you actually use in your wrapped API
// need full #include — forward declarations suffice for the typemaps.

namespace OEChem {
    class OEMolBase;
    class OEMCMolBase;
    class OEMol;
    class OEGraphMol;
    class OEAtomBase;
    class OEBondBase;
    class OEConfBase;
    class OEMatchBase;
    class OEMolDatabase;
    class oemolistream;
    class oemolostream;
    class OEQMol;
    class OEResidue;
    class OEUniMolecularRxn;
}

namespace OEBio {
    class OEDesignUnit;
    class OEHierView;
    class OEHierResidue;
    class OEHierFragment;
    class OEHierChain;
    class OEInteractionHint;
    class OEInteractionHintContainer;
}

namespace OEDocking {
    class OEReceptor;
}

namespace OEPlatform {
    class oeifstream;
    class oeofstream;
    class oeisstream;
    class oeosstream;
}

namespace OESystem {
    class OEScalarGrid;
    class OERecord;
    class OEMolRecord;
}

// ============================================================================
// Cross-runtime SWIG compatibility layer
// ============================================================================
// OpenEye's Python bindings use SWIG runtime v4; our module uses v5.
// Since the runtimes are separate, SWIG_TypeQuery cannot access OpenEye types.
// We use Python isinstance for type safety and directly extract the void*
// pointer from the SwigPyObject struct layout (stable across SWIG versions).
//
// This approach enables passing OpenEye objects between Python and C++ without
// serialization. The macros below generate the boilerplate for each type.

%{
// Minimal SwigPyObject layout compatible across SWIG runtime versions.
// The actual struct may have more fields, but ptr is always first after
// PyObject_HEAD.
struct _SwigPyObjectCompat {
    PyObject_HEAD
    void *ptr;
};

static void* _oeio_extract_swig_ptr(PyObject* obj) {
    PyObject* thisAttr = PyObject_GetAttrString(obj, "this");
    if (!thisAttr) {
        PyErr_Clear();
        return NULL;
    }
    void* ptr = ((_SwigPyObjectCompat*)thisAttr)->ptr;
    Py_DECREF(thisAttr);
    return ptr;
}

// ---- Type checker generator macro ----
// Generates a cached isinstance checker for an OpenEye Python type.
// TAG:    identifier suffix (e.g., oemolbase)
// MODULE: Python module string (e.g., "openeye.oechem")
// CLASS:  Python class name string (e.g., "OEMolBase")
#define DEFINE_OE_TYPE_CHECKER(TAG, MODULE, CLASS) \
    static PyObject* _oeio_oe_##TAG##_type = NULL; \
    static bool _oeio_is_##TAG(PyObject* obj) { \
        if (!_oeio_oe_##TAG##_type) { \
            PyObject* mod = PyImport_ImportModule(MODULE); \
            if (mod) { \
                _oeio_oe_##TAG##_type = PyObject_GetAttrString(mod, CLASS); \
                Py_DECREF(mod); \
            } \
            if (!_oeio_oe_##TAG##_type) return false; \
        } \
        return PyObject_IsInstance(obj, _oeio_oe_##TAG##_type) == 1; \
    }

// ---- Molecule types (openeye.oechem) ----
DEFINE_OE_TYPE_CHECKER(oemolbase,    "openeye.oechem", "OEMolBase")
DEFINE_OE_TYPE_CHECKER(oemcmolbase,  "openeye.oechem", "OEMCMolBase")
DEFINE_OE_TYPE_CHECKER(oemol,        "openeye.oechem", "OEMol")
DEFINE_OE_TYPE_CHECKER(oegraphmol,   "openeye.oechem", "OEGraphMol")
DEFINE_OE_TYPE_CHECKER(oeqmol,       "openeye.oechem", "OEQMol")

// ---- Atom / bond / conformer / residue (openeye.oechem) ----
DEFINE_OE_TYPE_CHECKER(oeatombase,   "openeye.oechem", "OEAtomBase")
DEFINE_OE_TYPE_CHECKER(oebondbase,   "openeye.oechem", "OEBondBase")
DEFINE_OE_TYPE_CHECKER(oeconfbase,   "openeye.oechem", "OEConfBase")
DEFINE_OE_TYPE_CHECKER(oeresidue,    "openeye.oechem", "OEResidue")
DEFINE_OE_TYPE_CHECKER(oematchbase,  "openeye.oechem", "OEMatchBase")

// ---- Molecule I/O (openeye.oechem) ----
DEFINE_OE_TYPE_CHECKER(oemolistream, "openeye.oechem", "oemolistream")
DEFINE_OE_TYPE_CHECKER(oemolostream, "openeye.oechem", "oemolostream")
DEFINE_OE_TYPE_CHECKER(oemoldatabase,"openeye.oechem", "OEMolDatabase")

// ---- Reactions (openeye.oechem) ----
DEFINE_OE_TYPE_CHECKER(oeunimolecularrxn, "openeye.oechem", "OEUniMolecularRxn")

// ---- Platform streams (openeye.oechem) ----
DEFINE_OE_TYPE_CHECKER(oeifstream,   "openeye.oechem", "oeifstream")
DEFINE_OE_TYPE_CHECKER(oeofstream,   "openeye.oechem", "oeofstream")
DEFINE_OE_TYPE_CHECKER(oeisstream,   "openeye.oechem", "oeisstream")
DEFINE_OE_TYPE_CHECKER(oeosstream,   "openeye.oechem", "oeosstream")

// ---- Records (openeye.oechem) ----
DEFINE_OE_TYPE_CHECKER(oerecord,     "openeye.oechem", "OERecord")
DEFINE_OE_TYPE_CHECKER(oemolrecord,  "openeye.oechem", "OEMolRecord")

// ---- Bio / hierarchy (openeye.oechem) ----
DEFINE_OE_TYPE_CHECKER(oedesignunit, "openeye.oechem", "OEDesignUnit")
DEFINE_OE_TYPE_CHECKER(oehierview,   "openeye.oechem", "OEHierView")
DEFINE_OE_TYPE_CHECKER(oehierresidue,"openeye.oechem", "OEHierResidue")
DEFINE_OE_TYPE_CHECKER(oehierfragment,"openeye.oechem","OEHierFragment")
DEFINE_OE_TYPE_CHECKER(oehierchain,  "openeye.oechem", "OEHierChain")
DEFINE_OE_TYPE_CHECKER(oeinteractionhint,          "openeye.oechem", "OEInteractionHint")
DEFINE_OE_TYPE_CHECKER(oeinteractionhintcontainer, "openeye.oechem", "OEInteractionHintContainer")

// ---- Grid (openeye.oegrid) ----
DEFINE_OE_TYPE_CHECKER(oescalargrid, "openeye.oegrid", "OEScalarGrid")

// ---- Docking (openeye.oedocking) ----
DEFINE_OE_TYPE_CHECKER(oereceptor,   "openeye.oedocking", "OEReceptor")

#undef DEFINE_OE_TYPE_CHECKER

// ---- OEScalarGrid return-type helper (zero-copy pointer swap) ----
static PyObject* _oeio_wrap_as_oe_grid(OESystem::OEScalarGrid* grid) {
    if (!grid) {
        Py_RETURN_NONE;
    }
    PyObject* oegrid_mod = PyImport_ImportModule("openeye.oegrid");
    if (!oegrid_mod) {
        delete grid;
        return NULL;
    }
    PyObject* grid_cls = PyObject_GetAttrString(oegrid_mod, "OEScalarGrid");
    Py_DECREF(oegrid_mod);
    if (!grid_cls) {
        delete grid;
        return NULL;
    }
    PyObject* oe_grid = PyObject_CallNoArgs(grid_cls);
    Py_DECREF(grid_cls);
    if (!oe_grid) {
        delete grid;
        return NULL;
    }
    PyObject* thisAttr = PyObject_GetAttrString(oe_grid, "this");
    if (!thisAttr) {
        PyErr_Clear();
        Py_DECREF(oe_grid);
        delete grid;
        return NULL;
    }
    _SwigPyObjectCompat* swig_this = (_SwigPyObjectCompat*)thisAttr;
    delete reinterpret_cast<OESystem::OEScalarGrid*>(swig_this->ptr);
    swig_this->ptr = grid;
    Py_DECREF(thisAttr);
    return oe_grid;
}
%}

// ============================================================================
// Typemap generator macros
// ============================================================================

// Generate const-ref and non-const-ref typemaps for a cross-runtime OpenEye type.
// CPP_TYPE: fully qualified C++ type (e.g., OEChem::OEMolBase)
// CHECKER:  isinstance checker function name
// ERR_MSG:  error message on type mismatch
%define OE_CROSS_RUNTIME_REF_TYPEMAPS(CPP_TYPE, CHECKER, ERR_MSG)

%typemap(in) const CPP_TYPE& (void *argp = 0, int res = 0) {
    res = SWIG_ConvertPtr($input, &argp, $descriptor, 0);
    if (!SWIG_IsOK(res)) {
        if (CHECKER($input)) {
            argp = _oeio_extract_swig_ptr($input);
            if (argp) res = SWIG_OK;
        }
    }
    if (!SWIG_IsOK(res)) {
        SWIG_exception_fail(SWIG_ArgError(res), ERR_MSG);
    }
    if (!argp) {
        SWIG_exception_fail(SWIG_NullReferenceError, "Null reference.");
    }
    $1 = reinterpret_cast< $1_ltype >(argp);
}

%typemap(typecheck, precedence=10) const CPP_TYPE& {
    void *vptr = 0;
    int res = SWIG_ConvertPtr($input, &vptr, $descriptor, SWIG_POINTER_NO_NULL);
    $1 = SWIG_IsOK(res) ? 1 : CHECKER($input) ? 1 : 0;
}

%typemap(in) CPP_TYPE& (void *argp = 0, int res = 0) {
    res = SWIG_ConvertPtr($input, &argp, $descriptor, 0);
    if (!SWIG_IsOK(res)) {
        if (CHECKER($input)) {
            argp = _oeio_extract_swig_ptr($input);
            if (argp) res = SWIG_OK;
        }
    }
    if (!SWIG_IsOK(res)) {
        SWIG_exception_fail(SWIG_ArgError(res), ERR_MSG);
    }
    if (!argp) {
        SWIG_exception_fail(SWIG_NullReferenceError, "Null reference.");
    }
    $1 = reinterpret_cast< $1_ltype >(argp);
}

%typemap(typecheck, precedence=10) CPP_TYPE& {
    void *vptr = 0;
    int res = SWIG_ConvertPtr($input, &vptr, $descriptor, SWIG_POINTER_NO_NULL);
    $1 = SWIG_IsOK(res) ? 1 : CHECKER($input) ? 1 : 0;
}

%enddef

// Generate nullable-pointer typemaps (accepts None) for a cross-runtime type.
%define OE_CROSS_RUNTIME_NULLABLE_PTR_TYPEMAPS(CPP_TYPE, CHECKER, ERR_MSG)

%typemap(in) const CPP_TYPE* (void *argp = 0, int res = 0) {
    if ($input == Py_None) {
        $1 = NULL;
    } else {
        res = SWIG_ConvertPtr($input, &argp, $descriptor, 0);
        if (!SWIG_IsOK(res)) {
            if (CHECKER($input)) {
                argp = _oeio_extract_swig_ptr($input);
                if (argp) res = SWIG_OK;
            }
        }
        if (!SWIG_IsOK(res)) {
            SWIG_exception_fail(SWIG_ArgError(res), ERR_MSG);
        }
        $1 = reinterpret_cast< $1_ltype >(argp);
    }
}

%typemap(typecheck, precedence=10) const CPP_TYPE* {
    if ($input == Py_None) {
        $1 = 1;
    } else {
        void *vptr = 0;
        int res = SWIG_ConvertPtr($input, &vptr, $descriptor, 0);
        $1 = SWIG_IsOK(res) ? 1 : CHECKER($input) ? 1 : 0;
    }
}

%enddef

// ============================================================================
// Typemap declarations for all OpenEye types
// ============================================================================
// Each type gets const-ref and non-const-ref typemaps. Types that commonly
// appear as optional parameters also get nullable-pointer typemaps.
// These are inert until a wrapped function signature uses the type.

// ---- Molecule hierarchy (OEChem) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEMolBase,    _oeio_is_oemolbase,    "Expected OEMolBase-derived object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEMCMolBase,  _oeio_is_oemcmolbase,  "Expected OEMCMolBase-derived object (OEMCMolBase or OEMol).")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEMol,        _oeio_is_oemol,        "Expected OEMol object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEGraphMol,   _oeio_is_oegraphmol,   "Expected OEGraphMol object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEQMol,       _oeio_is_oeqmol,       "Expected OEQMol object.")

// ---- Atom / bond / conformer / residue / match (OEChem) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEAtomBase,   _oeio_is_oeatombase,   "Expected OEAtomBase-derived object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEBondBase,   _oeio_is_oebondbase,   "Expected OEBondBase-derived object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEConfBase,   _oeio_is_oeconfbase,   "Expected OEConfBase-derived object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEResidue,    _oeio_is_oeresidue,    "Expected OEResidue object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEMatchBase,  _oeio_is_oematchbase,  "Expected OEMatchBase-derived object.")

// ---- Molecule I/O (OEChem) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::oemolistream,  _oeio_is_oemolistream, "Expected oemolistream object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::oemolostream,  _oeio_is_oemolostream, "Expected oemolostream object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEMolDatabase, _oeio_is_oemoldatabase,"Expected OEMolDatabase object.")

// ---- Reactions (OEChem) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEChem::OEUniMolecularRxn, _oeio_is_oeunimolecularrxn, "Expected OEUniMolecularRxn object.")

// ---- Platform streams (OEPlatform) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEPlatform::oeifstream, _oeio_is_oeifstream, "Expected oeifstream object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEPlatform::oeofstream, _oeio_is_oeofstream, "Expected oeofstream object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEPlatform::oeisstream, _oeio_is_oeisstream, "Expected oeisstream object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEPlatform::oeosstream, _oeio_is_oeosstream, "Expected oeosstream object.")

// ---- Records (OESystem) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OESystem::OERecord,    _oeio_is_oerecord,    "Expected OERecord object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OESystem::OEMolRecord, _oeio_is_oemolrecord, "Expected OEMolRecord object.")

// ---- Bio / hierarchy (OEBio) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEBio::OEDesignUnit,   _oeio_is_oedesignunit, "Expected OEDesignUnit object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEBio::OEHierView,     _oeio_is_oehierview,   "Expected OEHierView object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEBio::OEHierResidue,  _oeio_is_oehierresidue,"Expected OEHierResidue object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEBio::OEHierFragment,  _oeio_is_oehierfragment,"Expected OEHierFragment object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEBio::OEHierChain,    _oeio_is_oehierchain,  "Expected OEHierChain object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEBio::OEInteractionHint,          _oeio_is_oeinteractionhint,          "Expected OEInteractionHint object.")
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEBio::OEInteractionHintContainer, _oeio_is_oeinteractionhintcontainer, "Expected OEInteractionHintContainer object.")

// ---- Grid (OESystem) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OESystem::OEScalarGrid, _oeio_is_oescalargrid, "Expected OEScalarGrid-derived object.")
OE_CROSS_RUNTIME_NULLABLE_PTR_TYPEMAPS(OESystem::OEScalarGrid, _oeio_is_oescalargrid, "Expected OEScalarGrid or None.")

// OEScalarGrid return-type typemap (wraps C++ grid as native openeye.oegrid object)
%typemap(out) OESystem::OEScalarGrid* {
    $result = _oeio_wrap_as_oe_grid($1);
    if (!$result) SWIG_fail;
}

// ---- Grid-list input typemaps (cross-runtime) ----
// Convert a Python sequence of native openeye.oegrid.OEScalarGrid objects into a
// std::vector of (const) OEScalarGrid* by extracting each element's underlying
// pointer with the same proven primitives the single-grid typemaps use. We do
// NOT use SWIG %template vectors here: SWIG has no native knowledge of the
// cross-runtime OEScalarGrid type, and the OEScalarGrid* out-typemap transfers
// ownership (wrong for a borrowed vector element). Building the vector by hand
// keeps ownership with Python and lets the reader fill the caller's grids
// in-place (fill-through).
%typemap(in) const std::vector<OESystem::OEScalarGrid*>&
        (std::vector<OESystem::OEScalarGrid*> tmp, PyObject* keepalive = NULL) {
    // Materialize the sequence into a real tuple (keepalive) so every element
    // stays alive for the duration of the C++ call. Extracting a raw C++ pointer
    // and DECREF-ing the element first would be unsafe for a sequence whose
    // __getitem__ returns a fresh owning wrapper each call (the only reference
    // would drop and the pointer would dangle). PySequence_Tuple also rejects
    // non-sequences and reports a size error for us.
    keepalive = PySequence_Tuple($input);
    if (!keepalive) SWIG_exception_fail(SWIG_TypeError, "Expected a sequence of OEScalarGrid.");
    Py_ssize_t n = PyTuple_GET_SIZE(keepalive);
    for (Py_ssize_t i = 0; i < n; ++i) {
        PyObject* item = PyTuple_GET_ITEM(keepalive, i);  // borrowed (keepalive owns it)
        if (!_oeio_is_oescalargrid(item)) {
            Py_DECREF(keepalive); keepalive = NULL;
            SWIG_exception_fail(SWIG_TypeError, "Expected OEScalarGrid in sequence.");
        }
        void* p = _oeio_extract_swig_ptr(item);
        if (!p) {
            Py_DECREF(keepalive); keepalive = NULL;
            SWIG_exception_fail(SWIG_RuntimeError, "failed to extract grid pointer");
        }
        tmp.push_back(reinterpret_cast<OESystem::OEScalarGrid*>(p));
    }
    $1 = &tmp;
}
// Free the keepalive tuple after the wrapped call has consumed the pointers.
// Null-out on the in-typemap error paths above makes this a safe no-op there.
%typemap(freearg) const std::vector<OESystem::OEScalarGrid*>& {
    Py_XDECREF(keepalive$argnum);
}

%typemap(in) const std::vector<const OESystem::OEScalarGrid*>&
        (std::vector<const OESystem::OEScalarGrid*> tmp, PyObject* keepalive = NULL) {
    // See the non-const overload above: hold a tuple reference so no element is
    // freed before the C++ call reads its extracted pointer.
    keepalive = PySequence_Tuple($input);
    if (!keepalive) SWIG_exception_fail(SWIG_TypeError, "Expected a sequence of OEScalarGrid.");
    Py_ssize_t n = PyTuple_GET_SIZE(keepalive);
    for (Py_ssize_t i = 0; i < n; ++i) {
        PyObject* item = PyTuple_GET_ITEM(keepalive, i);  // borrowed (keepalive owns it)
        if (!_oeio_is_oescalargrid(item)) {
            Py_DECREF(keepalive); keepalive = NULL;
            SWIG_exception_fail(SWIG_TypeError, "Expected OEScalarGrid in sequence.");
        }
        void* p = _oeio_extract_swig_ptr(item);
        if (!p) {
            Py_DECREF(keepalive); keepalive = NULL;
            SWIG_exception_fail(SWIG_RuntimeError, "failed to extract grid pointer");
        }
        tmp.push_back(reinterpret_cast<const OESystem::OEScalarGrid*>(p));
    }
    $1 = &tmp;
}
%typemap(freearg) const std::vector<const OESystem::OEScalarGrid*>& {
    Py_XDECREF(keepalive$argnum);
}

// ---- Docking (OEDocking) ----
OE_CROSS_RUNTIME_REF_TYPEMAPS(OEDocking::OEReceptor, _oeio_is_oereceptor, "Expected OEReceptor object.")

// ============================================================================
// Include STL typemaps
// ============================================================================
%include "std_string.i"
%include "stdint.i"
%include "exception.i"

// ============================================================================
// Exception handling
// ============================================================================
// Python exception objects populated at module-load time via %init below.
// The %exception block raises the most-specific Python subclass that matches
// the C++ type, falling back to RuntimeError for foreign std::exceptions.
%{
static PyObject* _oeio_py_Error        = nullptr;
static PyObject* _oeio_py_FormatError  = nullptr;
static PyObject* _oeio_py_FileError    = nullptr;

/// Install the Python exception classes so %exception can raise them.
/// Called once from %pythoncode at module-import time.
static void _oeio_set_exception_types(PyObject* err,
                                      PyObject* fmt_err,
                                      PyObject* file_err) {
    Py_XINCREF(err);      _oeio_py_Error       = err;
    Py_XINCREF(fmt_err);  _oeio_py_FormatError = fmt_err;
    Py_XINCREF(file_err); _oeio_py_FileError   = file_err;
}
%}

%inline %{
void _install_exception_types(PyObject* err,
                              PyObject* fmt_err,
                              PyObject* file_err) {
    _oeio_set_exception_types(err, fmt_err, file_err);
}
%}

%exception {
    try {
        $action
    } catch (const oeio::FormatError& e) {
        PyErr_SetString(_oeio_py_FormatError, e.what());
        SWIG_fail;
    } catch (const oeio::FileError& e) {
        PyErr_SetString(_oeio_py_FileError, e.what());
        SWIG_fail;
    } catch (const oeio::Error& e) {
        PyErr_SetString(_oeio_py_Error, e.what());
        SWIG_fail;
    } catch (const oeio::HandoffKindError& e) {
        SWIG_exception(SWIG_ValueError, e.what());
    } catch (const std::exception& e) {
        SWIG_exception(SWIG_RuntimeError, e.what());
    } catch (...) {
        SWIG_exception(SWIG_RuntimeError, "Unknown C++ exception");
    }
}

// ============================================================================
// Additional STL typemaps
// ============================================================================
%include "std_vector.i"

// ============================================================================
// Version macros
// ============================================================================
#define OEIO_VERSION_MAJOR 0
#define OEIO_VERSION_MINOR 7
#define OEIO_VERSION_PATCH 1

// ============================================================================
// Header includes for SWIG compilation
// ============================================================================
%{
#include "oeio/oeio.h"
#include "oeio/format_handler.h"
#include "oeio/format_registry.h"
#include "oeio/oechem_config.h"
using namespace oeio;

// Force the linker to include the built-in handlers' objects from
// liboeio.a so that their OEIO_REGISTER_FORMAT static initializers run.
namespace oeio { void oeio_force_link_oechem_handler(); void oeio_force_link_cube_handler(); void oeio_force_link_fchk_handler(); void oeio_force_link_mmcif_handler(); }
static struct _OeioForceLink {
    _OeioForceLink() {
        oeio::oeio_force_link_oechem_handler();
        oeio::oeio_force_link_cube_handler();
        oeio::oeio_force_link_fchk_handler();
        oeio::oeio_force_link_mmcif_handler();
    }
} _oeio_force_link;
%}

// ============================================================================
// FormatInfo struct
// ============================================================================
namespace oeio {

struct FormatInfo {
    std::string name;
    std::vector<std::string> extensions;
    std::string description;
    bool supports_read;
    bool supports_write;
    bool supports_threaded_read;
    bool supports_threaded_write;
};

}  // namespace oeio

// Template instantiations for STL containers
%template(FormatInfoVector) std::vector<oeio::FormatInfo>;
%template(StringVector) std::vector<std::string>;

// ============================================================================
// FormatRegistry (limited API for Python)
// ============================================================================
namespace oeio {

class FormatRegistry {
public:
    static FormatRegistry& instance();
    std::vector<FormatInfo> formats() const;

private:
    FormatRegistry();
};

}  // namespace oeio

// ============================================================================
// OEChem config structs
// ============================================================================
namespace oeio {
namespace oechem {

const unsigned int CONF_TEST_DEFAULT = 0;
const unsigned int CONF_TEST_OMEGA = 1;
const unsigned int CONF_TEST_ABSOLUTE = 2;
const unsigned int CONF_TEST_ISOMERIC = 3;
const unsigned int CONF_TEST_ABS_CANONICAL = 4;

struct ReaderConfig {
    unsigned int format;
    unsigned int iflavor_format;
    unsigned int iflavor;
    unsigned int num_threads;
    unsigned int conf_test;
};

struct WriterConfig {
    unsigned int format;
    unsigned int oflavor_format;
    unsigned int oflavor;
    unsigned int num_threads;
};

}  // namespace oechem
}  // namespace oeio

// ============================================================================
// In-memory serialization (Capability A)
// ============================================================================
%{
#include "oeio/serialize.h"
%}

// Binary-safe payload type: a std::string carrying raw bytes. Distinct typemaps
// convert it to/from Python `bytes`, never `str`. These attach only to the
// specially-named oeio::Bytes typedef, so the default std::string<->str mapping
// used elsewhere in this module is untouched.
%typemap(out) oeio::Bytes {
    $result = PyBytes_FromStringAndSize($1.data(), (Py_ssize_t)$1.size());
}
%typemap(in) const oeio::Bytes& (oeio::Bytes tmp) {
    char* buf = nullptr; Py_ssize_t len = 0;
    if (PyBytes_AsStringAndSize($input, &buf, &len) != 0) SWIG_fail;
    // The copy runs in the input typemap, before the %exception try/catch wraps
    // the wrapped call, so a std::bad_alloc/length_error from a huge payload
    // would otherwise escape uncaught through the Python C API and abort. Convert
    // it to a Python exception here instead.
    try {
        tmp.assign(buf, (size_t)len);
    } catch (const std::bad_alloc&) {
        PyErr_NoMemory();
        SWIG_fail;
    } catch (const std::exception& e) {
        PyErr_SetString(PyExc_ValueError, e.what());
        SWIG_fail;
    }
    $1 = &tmp;
}
// The `in` typemap above uses a stack-local buffer, so nothing needs freeing.
// Override the default std_string freearg (reached via the Bytes->std::string
// typedef) which would reference an undeclared res$argnum for this type.
%typemap(freearg) const oeio::Bytes& "";

%{
#include <optional>

namespace oeio {

/// \brief Raised for a hand-off kind other than "mc" or "graph".
///
/// %exception maps it to ValueError; every other std::invalid_argument keeps
/// its RuntimeError mapping.
class HandoffKindError : public std::invalid_argument {
public:
    using std::invalid_argument::invalid_argument;
};

namespace {

const char* const HANDOFF_FAILED = "oeio: static-build molecule hand-off failed";

/// \brief A molecule owned by this module's OEChem, for the static-build
/// hand-off.
///
/// On a static OpenEye link, _oeio and Python's openeye.oechem are separate
/// OEChem copies whose tag registries give the same name different integers,
/// so a molecule touched by both holds data neither side can find. The
/// hand-off keeps each molecule on one side: C++ reads into or writes from a
/// HandoffMol, and the molecule crosses the boundary as OEB bytes. The kind
/// names the caller's molecule class: "mc" builds an OEMol, so the sources'
/// and sinks' OEMCMolBase dispatch (conf_test, conformer titles and data)
/// runs as it does for a Python OEMol on a shared build; "graph" builds an
/// OEGraphMol.
class HandoffMol {
public:
    explicit HandoffMol(const std::string& kind) {
        if (kind == "mc") {
            mc_.emplace();
        } else if (kind == "graph") {
            graph_.emplace();
        } else {
            throw HandoffKindError("oeio: unknown molecule kind '" + kind +
                                   "' (expected \"mc\" or \"graph\")");
        }
    }

    /// \brief The molecule, for sources, sinks and serializers.
    ///
    /// For "mc" this is the OEMCMolBase itself seen through its OEMolBase
    /// base, the same object a Python OEMol hands over on a shared build:
    /// sources and sinks dynamic_cast it back to OEMCMolBase, so conformers
    /// and their titles and data are kept.
    OEChem::OEMolBase& Mol() {
        if (mc_) return static_cast<OEChem::OEMolBase&>(mc_->MCMol());
        return graph_->SCMol();
    }

    /// \brief Encode the molecule as OEB.
    /// \throws FormatError When OEChem cannot encode it.
    std::string Encode() const {
        std::string data;
        const bool ok =
            mc_ ? OEChem::OEWriteMolToString(data, OEChem::OEFormat::OEB, false, mc_->MCMol())
                : OEChem::OEWriteMolToString(data, OEChem::OEFormat::OEB, false, graph_->SCMol());
        if (!ok) throw FormatError(HANDOFF_FAILED);
        return data;
    }

    /// \brief Replace the molecule with one decoded from OEB.
    /// \throws FormatError When `data` is not an OEB molecule.
    void Decode(const std::string& data) {
        const bool ok =
            mc_ ? OEChem::OEReadMolFromString(mc_->MCMol(), OEChem::OEFormat::OEB, false, data)
                : OEChem::OEReadMolFromString(graph_->SCMol(), OEChem::OEFormat::OEB, false, data);
        if (ok) return;
        // OEChem reports an atomless molecule as a failed read even after
        // decoding its title and data, and shared builds write such
        // molecules, so accept one that re-encodes to exactly these bytes.
        if (Mol().NumAtoms() == 0 && Encode() == data) return;
        throw FormatError(HANDOFF_FAILED);
    }

private:
    std::optional<OEChem::OEMol> mc_;
    std::optional<OEChem::OEGraphMol> graph_;
};

/// \brief New reference to a Python bytes object holding `data`.
PyObject* handoff_bytes(const std::string& data) {
    return PyBytes_FromStringAndSize(data.data(), static_cast<Py_ssize_t>(data.size()));
}

}  // namespace
}  // namespace oeio
%}

%{
/// \brief Encode one str bridge item (a pair's tag or value, or the MMCIF
/// block) to UTF-8 with surrogateescape, so a non-UTF-8 byte that came out of
/// oechem as a surrogate escape goes back in as the original byte.
static std::string _oeio_bridge_utf8(PyObject* item) {
    PyObject* raw = PyUnicode_AsEncodedString(item, "utf-8", "surrogateescape");
    if (!raw) throw std::invalid_argument("oeio: PDB data and the MMCIF block must be str");
    char* buf = nullptr;
    Py_ssize_t len = 0;
    if (PyBytes_AsStringAndSize(raw, &buf, &len) != 0) {
        Py_DECREF(raw);
        throw std::invalid_argument("oeio: PDB data and the MMCIF block must be str");
    }
    std::string out(buf, (size_t)len);
    Py_DECREF(raw);
    return out;
}
%}

%inline %{
namespace oeio {
// Alias so the typemaps above bind only to the bytes entry points.
using Bytes = std::string;

// --- string (text) entry points: default std::string<->str typemaps apply ---
std::string _mol_to_string(const OEChem::OEMolBase& mol, unsigned fmt,
                           unsigned flavor) {
    return mol_to_string(mol, fmt, flavor);
}
bool _mol_from_string(OEChem::OEMolBase& mol, const std::string& data,
                      unsigned fmt, unsigned flavor) {
    return mol_from_string(mol, data, fmt, flavor);
}

// --- bytes entry points: Bytes typemaps apply (binary-safe) ---
Bytes _mol_to_bytes(const OEChem::OEMolBase& mol, unsigned fmt,
                    unsigned flavor, bool gzip) {
    return mol_to_bytes(mol, fmt, flavor, gzip);
}
bool _mol_from_bytes(OEChem::OEMolBase& mol, const Bytes& data, unsigned fmt,
                     unsigned flavor, bool gzip) {
    return mol_from_bytes(mol, data, fmt, flavor, gzip);
}

// --- format-token entry points: the C++ string overloads, which send the
// mmCIF tokens to oeio's adapter. Python calls these for "cif"/"mmcif" only.
std::string _mol_to_string_token(const OEChem::OEMolBase& mol, const std::string& fmt,
                                 unsigned flavor) {
    return mol_to_string(mol, fmt, flavor);
}
bool _mol_from_string_token(OEChem::OEMolBase& mol, const std::string& data,
                            const std::string& fmt, unsigned flavor) {
    return mol_from_string(mol, data, fmt, flavor);
}
Bytes _mol_to_bytes_token(const OEChem::OEMolBase& mol, const std::string& fmt,
                          unsigned flavor, bool gzip) {
    return mol_to_bytes(mol, fmt, flavor, gzip);
}
bool _mol_from_bytes_token(OEChem::OEMolBase& mol, const Bytes& data,
                           const std::string& fmt, unsigned flavor, bool gzip) {
    return mol_from_bytes(mol, data, fmt, flavor, gzip);
}

// --- static-build hand-off serializers (see HandoffMol): the molecule crosses
// as OEB bytes, so each OEChem copy only touches molecules it built. The
// parsing forms return the parsed molecule as OEB bytes, or None when parsing
// fails.
Bytes _mol_to_bytes_oeb(const Bytes& data, const std::string& kind, unsigned fmt,
                        unsigned flavor, bool gzip) {
    HandoffMol local(kind);
    local.Decode(data);
    return mol_to_bytes(local.Mol(), fmt, flavor, gzip);
}
std::string _mol_to_string_oeb(const Bytes& data, const std::string& kind, unsigned fmt,
                               unsigned flavor) {
    HandoffMol local(kind);
    local.Decode(data);
    return mol_to_string(local.Mol(), fmt, flavor);
}
Bytes _mol_to_bytes_token_oeb(const Bytes& data, const std::string& kind,
                              const std::string& fmt, unsigned flavor, bool gzip) {
    HandoffMol local(kind);
    local.Decode(data);
    return mol_to_bytes(local.Mol(), fmt, flavor, gzip);
}
std::string _mol_to_string_token_oeb(const Bytes& data, const std::string& kind,
                                     const std::string& fmt, unsigned flavor) {
    HandoffMol local(kind);
    local.Decode(data);
    return mol_to_string(local.Mol(), fmt, flavor);
}
PyObject* _mol_from_bytes_oeb(const std::string& kind, const Bytes& payload, unsigned fmt,
                              unsigned flavor, bool gzip) {
    HandoffMol local(kind);
    if (!mol_from_bytes(local.Mol(), payload, fmt, flavor, gzip)) Py_RETURN_NONE;
    return handoff_bytes(local.Encode());
}
PyObject* _mol_from_string_oeb(const std::string& kind, const std::string& payload,
                               unsigned fmt, unsigned flavor) {
    HandoffMol local(kind);
    if (!mol_from_string(local.Mol(), payload, fmt, flavor)) Py_RETURN_NONE;
    return handoff_bytes(local.Encode());
}
PyObject* _mol_from_bytes_token_oeb(const std::string& kind, const Bytes& payload,
                                    const std::string& fmt, unsigned flavor, bool gzip) {
    HandoffMol local(kind);
    if (!mol_from_bytes(local.Mol(), payload, fmt, flavor, gzip)) Py_RETURN_NONE;
    return handoff_bytes(local.Encode());
}
PyObject* _mol_from_string_token_oeb(const std::string& kind, const std::string& payload,
                                     const std::string& fmt, unsigned flavor) {
    HandoffMol local(kind);
    if (!mol_from_string(local.Mol(), payload, fmt, flavor)) Py_RETURN_NONE;
    return handoff_bytes(local.Encode());
}

// --- static-build bridge for PDB data pairs and the MMCIF block ---
// On a static OpenEye link, oeio and Python's oechem keep separate tag
// registries, so PDB pairs and the MMCIF block set on one side are invisible
// to the other. These helpers read and write them through oeio's registry so
// Python can copy them across; on a shared link Python never calls them.

/// \brief List the molecule's PDB data pairs as seen through oeio's registry.
/// \param mol Molecule to inspect.
/// \return New reference to a list of (tag, value) str tuples.
PyObject* _bridge_pdb_pairs(OEChem::OEMolBase& mol) {
    PyObject* lst = PyList_New(0);
    if (!lst) return NULL;
    for (OESystem::OEIter<OEChem::OEPDBDataPair> p = OEChem::OEGetPDBDataPairs(mol); p; ++p) {
        const std::string tag = p->GetTag();
        const std::string value = p->GetValue();
        // surrogateescape matches what oechem's own GetValue returns, so a
        // non-UTF-8 header byte does not fail the conversion here.
        PyObject* tup = Py_BuildValue(
            "(NN)",
            PyUnicode_DecodeUTF8(tag.data(), (Py_ssize_t)tag.size(), "surrogateescape"),
            PyUnicode_DecodeUTF8(value.data(), (Py_ssize_t)value.size(), "surrogateescape"));
        if (!tup) { Py_DECREF(lst); return NULL; }
        if (PyList_Append(lst, tup) != 0) { Py_DECREF(tup); Py_DECREF(lst); return NULL; }
        Py_DECREF(tup);
    }
    return lst;
}

/// \brief Return the molecule's MMCIF block as seen through oeio's registry.
/// \param mol Molecule to inspect.
/// \return The block text, or "" when the molecule has none.
std::string _bridge_mmcif_block(OEChem::OEMolBase& mol) {
    return OEChem::OEHasMMCIFData(mol) ? OEChem::OEGetMMCIFData(mol) : std::string();
}

/// \brief Replace the molecule's oeio-registry PDB pairs and MMCIF block.
/// \param mol Molecule to update.
/// \param pairs Sequence of (tag, value) str 2-tuples, in record order.
/// \param block MMCIF block str; "" clears it. Taken as a Python object, not
/// std::string, so it gets the same surrogateescape encoding as the pairs.
void _bridge_apply(OEChem::OEMolBase& mol, PyObject* pairs, PyObject* block) {
    // Parse everything before touching the molecule, so a malformed list
    // leaves it as it was.
    const std::string block_text = _oeio_bridge_utf8(block);
    std::vector<std::pair<std::string, std::string>> parsed;
    const Py_ssize_t n = PySequence_Size(pairs);
    if (n < 0) throw std::invalid_argument("oeio: PDB data pairs must be a sequence");
    parsed.reserve((size_t)n);
    for (Py_ssize_t i = 0; i < n; ++i) {
        PyObject* pair = PySequence_GetItem(pairs, i);
        if (!pair) throw std::invalid_argument("oeio: cannot read PDB data pair");
        if (!PyTuple_Check(pair) || PyTuple_Size(pair) != 2) {
            Py_DECREF(pair);
            throw std::invalid_argument("oeio: each PDB data pair must be a (tag, value) tuple");
        }
        try {
            parsed.emplace_back(_oeio_bridge_utf8(PyTuple_GetItem(pair, 0)),
                                _oeio_bridge_utf8(PyTuple_GetItem(pair, 1)));
        } catch (...) {
            Py_DECREF(pair);
            throw;
        }
        Py_DECREF(pair);
    }
    OEChem::OEClearPDBData(mol);
    for (const auto& [tag, value] : parsed) OEChem::OEAddPDBData(mol, tag, value);
    if (block_text.empty()) {
        OEChem::OEClearMMCIFData(mol);
    } else {
        OEChem::OESetMMCIFData(mol, block_text);
    }
}

/// \brief Remove the oeio-registry PDB pairs and MMCIF block from a molecule.
/// \param mol Molecule to update; data under Python's registry is untouched.
void _bridge_clear(OEChem::OEMolBase& mol) {
    OEChem::OEClearPDBData(mol);
    OEChem::OEClearMMCIFData(mol);
}

unsigned _resolve_format(const std::string& fmt) { return resolve_format(fmt); }
}  // namespace oeio
%}

// ============================================================================
// Reader and Writer handles (Python-specific wrappers)
// ============================================================================
%newobject oeio::_open_reader;
%newobject oeio::_open_writer;

// Declare the classes for SWIG without constructors (Python never calls them directly)
// Note: next() takes OEMolBase& (not OEGraphMol&) because the cross-SWIG-runtime
// pointer extracted from Python openeye.oechem.OEGraphMol objects points to an
// internal OEMolBase implementation, NOT to an OEGraphMol handle.
namespace oeio {
class _ReaderHandle {
public:
    bool next(OEChem::OEMolBase& mol);
    // Position in the input, or -1 when the source does not track one.
    long long tell();
    // Read mol + up to grids.size() grids (filled in place via the grid-list
    // input typemap). Returns N (>=0), the record's grid count, or -1 at EOF.
    int next_grids(OEChem::OEMolBase& mol,
                   const std::vector<OESystem::OEScalarGrid*>& grids);
    // Read mol + all N grids; returns a Python tuple of native OEScalarGrid
    // objects, or None at end-of-stream. Used by with_grids().
    PyObject* next_grid_tuple(OEChem::OEMolBase& mol);
    // Static-build hand-off (see HandoffMol): read the next record into a
    // molecule of `kind` ("mc" or "graph") owned by this module's OEChem and
    // return it as OEB bytes, or None at end of stream.
    PyObject* next_oeb(const std::string& kind);
    // As next_grids, for the hand-off: returns (n, bytes), or None at EOF.
    PyObject* next_grids_oeb(const std::string& kind,
                             const std::vector<OESystem::OEScalarGrid*>& grids);
    // As next_grid_tuple, for the hand-off: returns (bytes, grids), or None.
    PyObject* next_grid_tuple_oeb(const std::string& kind);
    // Enumerate the molecule's C++-set scalar generic data as (name, value)
    // tuples, with names resolved through oeio's OpenEye tag registry. Lets a
    // static build hand values back to Python for re-attach under Python's
    // registry. Returns a new reference to a list.
    PyObject* generic_data_pairs(OEChem::OEMolBase& mol);
private:
    _ReaderHandle();
};

class _WriterHandle {
public:
    // Molecule-only write (renamed from append so the Python `append` added via
    // %extend can dispatch without hiding this path). CUBE raises here.
    bool append_mol(const OEChem::OEMolBase& mol);
    // Write mol + grids (converted from a Python sequence via the input typemap).
    bool append_grids(const OEChem::OEMolBase& mol,
                      const std::vector<const OESystem::OEScalarGrid*>& grids);
    // Static-build hand-off (see HandoffMol): decode OEB bytes made by
    // Python's OEChem into a molecule of `kind` owned by this module's
    // OEChem, then write it as append_mol / append_grids would.
    bool append_oeb(const Bytes& data, const std::string& kind);
    bool append_grids_oeb(const Bytes& data, const std::string& kind,
                          const std::vector<const OESystem::OEScalarGrid*>& grids);
    void close();
    ~_WriterHandle();
private:
    _WriterHandle();
};
_ReaderHandle* _open_reader(const std::string& path);
_ReaderHandle* _open_reader(const std::string& path, const oechem::ReaderConfig& config);
_WriterHandle* _open_writer(const std::string& path);
_WriterHandle* _open_writer(const std::string& path, const oechem::WriterConfig& config);

}  // namespace oeio

// Full C++ definitions and factory functions (compiled but not parsed by SWIG)
%{
namespace oeio {

class _ReaderHandle {
public:
    _ReaderHandle(std::unique_ptr<MolSource> source)
        : source_(std::move(source)) {}

    /// Read the next molecule into an OEMolBase reference.
    ///
    /// Dispatches to MolSource::next(OEMolBase&) which is overridden by
    /// OEChemMolSource for zero-copy reading directly into the Python
    /// molecule's OEMolBase implementation. The source is responsible
    /// for clearing the molecule before reading.
    bool next(OEChem::OEMolBase& mol) {
        if (!source_) return false;
        return source_->next(mol);
    }

    /// Position in the input, or -1 when the source does not track one.
    long long tell() {
        if (!source_) return -1;
        auto pos = source_->position();
        return pos ? static_cast<long long>(*pos) : -1;
    }

    /// Read mol + fill up to grids.size() caller-owned grids in place.
    /// Returns N (the record's grid count, >= 0) or -1 at end-of-stream.
    int next_grids(OEChem::OEMolBase& mol,
                   const std::vector<OESystem::OEScalarGrid*>& grids) {
        if (!source_) return -1;
        int n = 0;
        if (!source_->next(mol, grids, &n)) return -1;
        return n;
    }

    /// Read mol + all N grids and wrap them as a Python tuple of native
    /// openeye.oegrid.OEScalarGrid objects. Returns a new reference to the
    /// tuple, or a new reference to Py_None at end-of-stream. Ownership of each
    /// heap grid transfers to the Python object via _oeio_wrap_as_oe_grid.
    PyObject* next_grid_tuple(OEChem::OEMolBase& mol) {
        if (!source_) Py_RETURN_NONE;
        std::vector<OESystem::OEScalarGrid> owned;
        if (!source_->next(mol, owned)) Py_RETURN_NONE;
        PyObject* tup = PyTuple_New(static_cast<Py_ssize_t>(owned.size()));
        if (!tup) return NULL;
        for (std::size_t i = 0; i < owned.size(); ++i) {
            // Copy each grid onto the heap; _oeio_wrap_as_oe_grid adopts it. The
            // copy allocates, so guard against a throw leaving the partially
            // built tuple (and its already-inserted wrappers) leaked.
            OESystem::OEScalarGrid* heap = nullptr;
            try {
                heap = new OESystem::OEScalarGrid(owned[i]);
            } catch (...) {
                Py_DECREF(tup);
                throw;
            }
            PyObject* py = _oeio_wrap_as_oe_grid(heap);
            if (!py) { Py_DECREF(tup); return NULL; }
            PyTuple_SET_ITEM(tup, static_cast<Py_ssize_t>(i), py);  // steals ref
        }
        return tup;
    }

    /// Hand-off read: the next record as OEB bytes, or None at end of stream.
    PyObject* next_oeb(const std::string& kind) {
        HandoffMol local(kind);
        if (!next(local.Mol())) Py_RETURN_NONE;
        return handoff_bytes(local.Encode());
    }

    /// Hand-off read with caller-owned grids: (n, bytes), or None at EOF.
    PyObject* next_grids_oeb(const std::string& kind,
                             const std::vector<OESystem::OEScalarGrid*>& grids) {
        HandoffMol local(kind);
        const int n = next_grids(local.Mol(), grids);
        if (n < 0) Py_RETURN_NONE;
        PyObject* data = handoff_bytes(local.Encode());
        if (!data) return NULL;
        return Py_BuildValue("(iN)", n, data);
    }

    /// Hand-off read with all grids: (bytes, grids), or None at EOF.
    PyObject* next_grid_tuple_oeb(const std::string& kind) {
        HandoffMol local(kind);
        PyObject* grids = next_grid_tuple(local.Mol());
        if (grids == NULL || grids == Py_None) return grids;
        PyObject* data = NULL;
        try {
            data = handoff_bytes(local.Encode());
        } catch (...) {
            Py_DECREF(grids);
            throw;
        }
        if (!data) {
            Py_DECREF(grids);
            return NULL;
        }
        return Py_BuildValue("(NN)", data, grids);
    }

    /// Enumerate the molecule's scalar generic data as (name, value) tuples.
    ///
    /// Names are resolved through THIS module's OpenEye tag registry — the one
    /// that set the data. When oeio is linked statically, that registry differs
    /// from the Python oechem module's, so a string tag set from C++ is not
    /// resolvable by name from Python; the value is physically on the molecule
    /// but addressed by the other registry's integer. Handing (name, value) back
    /// lets Python re-attach it under its own registry. Only scalar data
    /// (int/double/float/bool/string) is surfaced; other data is left untouched.
    /// Returns a new reference to a Python list of (str, value) tuples.
    PyObject* generic_data_pairs(OEChem::OEMolBase& mol) {
        PyObject* lst = PyList_New(0);
        if (!lst) return NULL;
        for (OESystem::OEIter<OESystem::OEBaseData> it = mol.GetDataIter(); it; ++it) {
            const unsigned int tag = it->GetTag();
            const char* name = OESystem::OEGetTag(tag);
            if (!name || !name[0]) continue;
            const void* dtype = it->GetDataType();
            PyObject* val = NULL;
            if (dtype == OESystem::OEGetDataType<int>()) {
                val = PyLong_FromLong(mol.GetIntData(tag));
            } else if (dtype == OESystem::OEGetDataType<double>()) {
                val = PyFloat_FromDouble(mol.GetDoubleData(tag));
            } else if (dtype == OESystem::OEGetDataType<float>()) {
                val = PyFloat_FromDouble(static_cast<double>(mol.GetFloatData(tag)));
            } else if (dtype == OESystem::OEGetDataType<bool>()) {
                val = PyBool_FromLong(mol.GetBoolData(tag) ? 1 : 0);
            } else if (dtype == OESystem::OEGetDataType<std::string>()) {
                val = PyUnicode_FromString(mol.GetStringData(tag).c_str());
            } else {
                continue;  // non-scalar generic data: leave as-is
            }
            if (!val) { Py_DECREF(lst); return NULL; }
            PyObject* pyname = PyUnicode_FromString(name);
            if (!pyname) { Py_DECREF(val); Py_DECREF(lst); return NULL; }
            PyObject* tup = PyTuple_Pack(2, pyname, val);
            Py_DECREF(pyname);
            Py_DECREF(val);
            if (!tup) { Py_DECREF(lst); return NULL; }
            if (PyList_Append(lst, tup) != 0) { Py_DECREF(tup); Py_DECREF(lst); return NULL; }
            Py_DECREF(tup);
        }
        return lst;
    }

private:
    std::unique_ptr<MolSource> source_;
};

class _WriterHandle {
public:
    _WriterHandle(std::unique_ptr<MolSink> sink)
        : sink_(std::move(sink)) {}

    bool append_mol(const OEChem::OEMolBase& mol) {
        return sink_ ? sink_->write(mol) : false;
    }

    bool append_grids(const OEChem::OEMolBase& mol,
                      const std::vector<const OESystem::OEScalarGrid*>& grids) {
        return sink_ ? sink_->write(mol, grids) : false;
    }

    bool append_oeb(const Bytes& data, const std::string& kind) {
        HandoffMol local(kind);
        local.Decode(data);
        return append_mol(local.Mol());
    }

    bool append_grids_oeb(const Bytes& data, const std::string& kind,
                          const std::vector<const OESystem::OEScalarGrid*>& grids) {
        HandoffMol local(kind);
        local.Decode(data);
        return append_grids(local.Mol(), grids);
    }

    void close() {
        if (sink_) {
            sink_->close();
            sink_.reset();
        }
    }

    ~_WriterHandle() {
        close();
    }

private:
    std::unique_ptr<MolSink> sink_;
};

/// Create a reader handle for a file path, handing ``config`` to the handler.
_ReaderHandle* _open_reader_with(const std::string& path, const std::any& config) {
    auto* handler = FormatRegistry::instance().lookup(path);
    if (!handler) {
        throw FormatError(
            "oeio: unrecognized file extension for '" + path + "'");
    }
    auto source = handler->make_reader(path, config);
    if (!source) {
        throw FileError(
            "oeio: failed to create reader for '" + path + "'");
    }
    return new _ReaderHandle(std::move(source));
}

/// Create a writer handle for a file path, handing ``config`` to the handler.
_WriterHandle* _open_writer_with(const std::string& path, const std::any& config) {
    auto* handler = FormatRegistry::instance().lookup(path);
    if (!handler) {
        throw FormatError(
            "oeio: unrecognized file extension for '" + path + "'");
    }
    auto sink = handler->make_writer(path, config);
    if (!sink) {
        throw FileError(
            "oeio: failed to create writer for '" + path + "'");
    }
    return new _WriterHandle(std::move(sink));
}

/// Create a reader handle for a file path with the handler's default config.
_ReaderHandle* _open_reader(const std::string& path) {
    return _open_reader_with(path, std::any{});
}

/// Create a reader handle for a file path with an OEChem reader config.
_ReaderHandle* _open_reader(const std::string& path, const oechem::ReaderConfig& config) {
    return _open_reader_with(path, std::any(config));
}

/// Create a writer handle for a file path with the handler's default config.
_WriterHandle* _open_writer(const std::string& path) {
    return _open_writer_with(path, std::any{});
}

/// Create a writer handle for a file path with an OEChem writer config.
_WriterHandle* _open_writer(const std::string& path, const oechem::WriterConfig& config) {
    return _open_writer_with(path, std::any(config));
}

}  // namespace oeio
%}

// ============================================================================
// Context manager protocol for _WriterHandle
// ============================================================================
%extend oeio::_WriterHandle {
%pythoncode %{
    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False

    def append(self, mol, *grids):
        """Write a molecule, optionally with one or more scalar grids.

        Without grids, this writes the molecule via the molecule-only path
        (formats with no grid support write as before; the CUBE format, which
        requires at least one grid, raises ``FormatError``). With grids, it
        writes the molecule plus grids in one record.

        :param mol: An ``oechem`` molecule to write.
        :param grids: Zero or more ``oegrid.OEScalarGrid`` to write alongside.
        :returns: ``True`` on success.
        :raises FormatError: If the format cannot represent the request (e.g.
            a grid-less CUBE write).
        """
        if not grids:
            return _write_bridged(mol, self.append_mol)
        return _write_bridged(mol, self.append_grids, list(grids))
%}
}

// ============================================================================
// Module-level Python convenience API
// ============================================================================
%pythoncode %{
class Error(RuntimeError):
    """Base class for all oeio exceptions."""


class FormatError(Error):
    """Raised when a file extension or format hint is not registered."""


class FileError(Error):
    """Raised when a file cannot be opened or a reader/writer cannot be created."""


def _needs_data_reattach():
    """True when C++-set generic data must be re-attached under Python's registry.

    On a shared OpenEye link, oeio and Python's ``oechem`` share one
    ``liboesystem`` tag registry, so data set from C++ is already resolvable by
    name from Python and re-attaching is unnecessary — skipping it keeps the read
    hot path free of per-molecule enumeration (measured ~16% faster on a
    SD-tagged SDF read). On a static link the registries differ and re-attach is
    required. Unknown builds default to re-attaching (correctness over speed).

    This is evaluated once at import, not per molecule.
    """
    try:
        from . import _build_info
    except Exception:
        return True
    return getattr(_build_info, "OPENEYE_LIBRARY_TYPE", "STATIC") != "SHARED"


_NEEDS_DATA_REATTACH = _needs_data_reattach()


def _oechem_text(text):
    """Return ``text`` in a form Python's ``oechem`` setters accept.

    The bridge hands bytes that are not UTF-8 (e.g. a Latin-1 header byte) to
    Python as surrogate escapes, which ``oechem.OEAddPDBData`` and
    ``OESetMMCIFData`` reject. Replacing just those bytes with U+FFFD keeps a
    stray byte from failing the whole read.

    :param text: A str from the bridge.
    :returns: ``text``, or a copy with invalid bytes replaced.
    """
    try:
        text.encode("utf-8")
        return text
    except UnicodeEncodeError:
        return text.encode("utf-8", "surrogateescape").decode("utf-8", "replace")


def _oechem_pairs(pairs):
    """Return bridge ``(tag, value)`` pairs with :func:`_oechem_text` applied."""
    return [(_oechem_text(tag), _oechem_text(value)) for tag, value in pairs]


def _reattach_structure_data(mol):
    """Copy C++-set PDB data pairs and the MMCIF block into Python's registry.

    On a static OpenEye link, oeio's readers attach PDB pairs and the MMCIF
    block under oeio's tag registry, where Python's ``oechem`` cannot see them.
    This copies them across unless Python already sees its own.

    When the copy is exact, the oeio-registry copies are removed, so a later
    write cannot pick up stale data that the caller edited from Python. When
    it is not (a byte that is not UTF-8, which Python's ``oechem`` setters
    cannot hold), they stay as the byte-exact original, and
    :func:`_write_bridged` writes each pair, and the block, from them for as
    long as Python's copy of that pair or block is unedited. Call only when
    :data:`_NEEDS_DATA_REATTACH`.

    :param mol: The molecule just read from C++.
    """
    from openeye import oechem

    pairs = _bridge_pdb_pairs(mol)
    block = _bridge_mmcif_block(mol)
    text_pairs = _oechem_pairs(pairs)
    text_block = _oechem_text(block)
    if pairs and not oechem.OEHasPDBData(mol):
        for tag, value in text_pairs:
            oechem.OEAddPDBData(mol, tag, value)
    if block and not oechem.OEHasMMCIFData(mol):
        oechem.OESetMMCIFData(mol, text_block)
    if text_pairs == pairs and text_block == block:
        _bridge_clear(mol)


def _merge_kept_pairs(pairs, kept_pairs):
    """Return Python's pairs, each unedited one replaced by its kept original.

    A pair is unedited when its text equals a kept pair's text under
    :func:`_oechem_text`, which is how the read put it into Python's registry.
    The kept pair holds the bytes as read, so a non-UTF-8 byte in a pair the
    caller left alone is written as read rather than as U+FFFD, even when
    another pair was edited.

    Kept pairs whose bytes differ but whose text is the same (0xC9 and 0xD1
    both become U+FFFD) look identical from Python, so an edit that removes
    or moves one of them cannot be traced to a record. For such text, every
    Python pair is written as Python holds it: mapping by order could give a
    survivor the bytes of the record the caller removed. Text whose kept
    pairs all hold the same bytes maps to those bytes, which are then the
    pair's own whichever record it came from.

    :param pairs: Python's ``(tag, value)`` pairs, in record order.
    :param kept_pairs: The oeio-registry pairs from :func:`_bridge_pdb_pairs`.
    :returns: The pairs to hand to C++, in Python's order.
    """
    originals = {}
    for raw in kept_pairs:
        originals.setdefault((_oechem_text(raw[0]), _oechem_text(raw[1])), set()).add(raw)
    merged = []
    for pair in pairs:
        same = originals.get((_oechem_text(pair[0]), _oechem_text(pair[1])))
        merged.append(next(iter(same)) if same and len(same) == 1 else pair)
    return merged


def _write_bridged(mol, write, *args):
    """Call ``write(mol, *args)`` with Python's PDB data visible to C++.

    On a static OpenEye link, the PDB pairs and MMCIF block a caller sees from
    Python live under Python's tag registry, so oeio's writers would miss them.
    For the duration of the write, Python's pairs and block replace the
    oeio-registry copies kept by :func:`_reattach_structure_data`, so a
    Python-side edit wins; but each pair, and the block, that Python holds
    unedited is written from the kept copy, which is byte-exact, wherever the
    kept copy it came from is unambiguous (see :func:`_merge_kept_pairs`).
    The kept copies are put back afterwards, leaving the molecule as it was.
    On a shared link this calls ``write`` directly.

    :param mol: The molecule to write.
    :param write: The C++ write entry point; ``mol`` is its first argument.
    :param args: Further arguments for ``write``.
    :returns: Whatever ``write`` returns.
    """
    if not _NEEDS_DATA_REATTACH:
        return write(mol, *args)
    from openeye import oechem

    pairs = [(p.GetTag(), p.GetValue()) for p in oechem.OEGetPDBDataPairs(mol)]
    block = oechem.OEGetMMCIFData(mol) if oechem.OEHasMMCIFData(mol) else ""
    kept_pairs = _bridge_pdb_pairs(mol)
    kept_block = _bridge_mmcif_block(mol)
    unedited_block = _oechem_text(kept_block) == block
    if unedited_block and _oechem_pairs(kept_pairs) == pairs:
        return write(mol, *args)
    _bridge_apply(mol, _merge_kept_pairs(pairs, kept_pairs),
                  kept_block if unedited_block else block)
    try:
        return write(mol, *args)
    finally:
        _bridge_apply(mol, kept_pairs, kept_block)


class Reader:
    """Iterable, closeable molecule reader.

    Returned by :func:`oeio.read`. Can be iterated directly or used as a
    context manager for deterministic cleanup::

        with oeio.read("mols.sdf") as reader:
            for mol in reader:
                ...

    :ivar _handle: Underlying ``_ReaderHandle`` or ``None`` after close.
    :ivar _closed: ``True`` once :meth:`close` has been called.
    """

    def __init__(self, handle):
        self._handle = handle
        self._closed = False

    def _reattach_cpp_data(self, mol):
        """Make C++-set scalar generic data visible from Python by string tag.

        oeio's C++ readers set typed scalars (e.g. an FCHK ``Total Energy``)
        through their own OpenEye tag registry. On a shared OpenEye link that is
        the same registry Python's ``oechem`` uses, so the data already resolves
        by name and this is a no-op (``HasData`` is already True for each). On a
        static link the two registries differ, so the value sits on the molecule
        under the other registry's integer tag and ``GetData("Total Energy")``
        misses; here each value is surfaced by name (resolved through oeio's
        registry) and re-attached under Python's registry when not already
        visible. PDB data pairs and the MMCIF block, which this enumeration
        does not reach, cross over through :func:`_reattach_structure_data`.
        Idempotent, so it is safe to call after every read.

        Gated on a shared build (see :func:`_needs_data_reattach`) so the read
        hot path pays nothing where re-attach would be a no-op.
        """
        if not _NEEDS_DATA_REATTACH:
            return
        _reattach_structure_data(mol)
        for name, value in self._handle.generic_data_pairs(mol):
            if not mol.HasData(name):
                mol.SetData(name, value)

    def __iter__(self):
        from openeye import oechem

        if self._closed:
            raise ValueError("I/O operation on closed reader")
        mol = oechem.OEMol()
        while True:
            if self._closed:
                raise ValueError("I/O operation on closed reader")
            if not self._handle.next(mol):
                break
            self._reattach_cpp_data(mol)
            yield mol
            mol = oechem.OEMol()

    def __next__(self):
        """Return the next molecule, raising ``StopIteration`` at end-of-stream.

        Lets a reader be advanced one molecule at a time with the built-in
        ``next()``. Each call allocates and returns a fresh ``OEMol``.

        :returns: The next ``OEMol``.
        :raises StopIteration: At end-of-stream.
        :raises ValueError: If the reader is closed.
        """
        from openeye import oechem

        if self._closed:
            raise ValueError("I/O operation on closed reader")
        mol = oechem.OEMol()
        if not self._handle.next(mol):
            raise StopIteration
        self._reattach_cpp_data(mol)
        return mol

    def read_into(self, mol, *grids):
        """Read the next molecule (and optionally grids) into caller-owned objects.

        Without grids, this reuses ``mol`` as the buffer and returns ``True``
        while records remain, ``False`` at end-of-stream. With one or more
        grids, it additionally fills ``min(len(grids), N)`` of them and returns
        ``N`` (the record's grid count) on success, or ``None`` at
        end-of-stream. ``N == 0`` is a valid non-EOF read (a molecule with no
        grids), distinct from ``None``.

        :param mol: An ``oechem`` molecule to populate.
        :param grids: Zero or more ``oegrid.OEScalarGrid`` to fill in place.
        :returns: ``bool`` when no grids are passed; ``int`` or ``None`` when
            grids are passed.
        :raises ValueError: If the reader is closed.
        """
        if self._closed:
            raise ValueError("I/O operation on closed reader")
        if not grids:
            ok = self._handle.next(mol)
            if ok:
                self._reattach_cpp_data(mol)
            return ok
        n = self._handle.next_grids(mol, list(grids))
        if n >= 0:
            self._reattach_cpp_data(mol)
        return None if n < 0 else n

    def with_grids(self):
        """Iterate ``(molecule, grids)`` records, ``grids`` being all N grids.

        Each record yields a fresh ``OEMol`` and a tuple of native
        ``oegrid.OEScalarGrid`` objects (empty for a molecule with no grids).
        Only valid directly on a ``read(...)`` range, not after
        ``filter``/``transform`` (which yield molecules only).

        :returns: Generator of ``(OEMol, tuple-of-OEScalarGrid)``.
        :raises ValueError: If the reader is closed.
        """
        from openeye import oechem

        if self._closed:
            raise ValueError("I/O operation on closed reader")
        while True:
            if self._closed:
                raise ValueError("I/O operation on closed reader")
            mol = oechem.OEMol()
            grids = self._handle.next_grid_tuple(mol)
            if grids is None:
                break
            self._reattach_cpp_data(mol)
            yield mol, grids

    def as_type(self, cls):
        """Iterate molecules as instances of ``cls``.

        :param cls: An ``oechem`` molecule class (``OEMol``, ``OEGraphMol``,
            or ``OEQMol``).
        :returns: A generator yielding fresh ``cls`` instances.
        :raises ValueError: If the reader is closed.
        :raises TypeError: If ``cls`` is not an ``OEMolBase`` subclass.
        """
        from openeye import oechem

        if self._closed:
            raise ValueError("I/O operation on closed reader")
        if not (isinstance(cls, type) and issubclass(cls, oechem.OEMolBase)):
            raise TypeError(
                "as_type() requires an oechem OEMolBase subclass, "
                "got {!r}".format(cls))
        mol = cls()
        while True:
            if self._closed:
                raise ValueError("I/O operation on closed reader")
            if not self._handle.next(mol):
                break
            self._reattach_cpp_data(mol)
            yield mol
            mol = cls()

    def tell(self):
        """Return the reader's position in the input, or ``None``.

        For OEChem formats this is ``oemolistream.tell()``: the offset of the
        next record in the uncompressed input. Formats that do not track a
        position return ``None``.

        :returns: An ``int`` offset, or ``None``.
        :raises ValueError: If the reader is closed.
        """
        if self._closed:
            raise ValueError("I/O operation on closed reader")
        pos = self._handle.tell()
        return None if pos < 0 else pos

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False

    def close(self):
        """Release the underlying reader. Idempotent."""
        if not self._closed:
            self._handle = None
            self._closed = True


def read(path, config=None):
    """Open a molecule reader for ``path``.

    :param path: Path to a molecular file.
    :param config: Optional :class:`ReaderConfig` (format override, input
        flavor, and ``conf_test`` for OEChem-native formats; other built-in
        formats ignore it). ``conf_test`` applies when reading ``OEMol`` (the
        default); ``OEGraphMol`` reads, e.g. ``as_type(oechem.OEGraphMol)``,
        ignore it.
    :returns: A :class:`Reader` that is both iterable and a context manager.
    :raises TypeError: If ``config`` is not a :class:`ReaderConfig`.
    :raises FormatError: If the extension is unknown or names a format OEChem
        cannot read (e.g. ``.inchikey``).

    Example::

        with oeio.read("input.sdf") as reader:
            for mol in reader:
                print(mol.GetTitle())
    """
    if config is None:
        handle = _open_reader(str(path))
    else:
        handle = _open_reader(str(path), config)
    return Reader(handle)


def write(path, config=None):
    """Create a molecule writer for a file path.

    Returns a context manager that wraps a _WriterHandle.

    :param path: Path to write to.
    :param config: Optional :class:`WriterConfig` (format override and output
        flavor for OEChem-native formats; other built-in formats ignore it).
    :returns: _WriterHandle context manager.
    :raises TypeError: If ``config`` is not a :class:`WriterConfig`.
    :raises FormatError: If the extension is unknown or names a format OEChem
        cannot write (e.g. ``.rdf``).

    Example::

        with oeio.write("output.sdf") as writer:
            for mol in oeio.read("input.sdf"):
                writer.append(mol)
    """
    if config is None:
        return _open_writer(str(path))
    return _open_writer(str(path), config)


def filter(iterable, predicate):
    """Filter molecules from an iterable by a predicate.

    :param iterable: An iterable of molecules (e.g., from read()).
    :param predicate: Function that takes an OEMolBase and returns bool.
    :returns: Generator yielding molecules that satisfy the predicate.

    Example::

        heavy = oeio.filter(oeio.read("in.sdf"),
            lambda mol: mol.NumAtoms() > 10)
    """
    for mol in iterable:
        if predicate(mol):
            yield type(mol)(mol)


def transform(iterable, func):
    """Transform molecules from an iterable in-place.

    :param iterable: An iterable of molecules (e.g., from read()).
    :param func: Function that takes a molecule (OEMolBase) and modifies it in-place.
    :returns: Generator yielding transformed molecules.

    Example::

        prepared = oeio.transform(oeio.read("in.sdf"),
            lambda mol: oechem.OEAddExplicitHydrogens(mol))
    """
    for mol in iterable:
        func(mol)
        yield type(mol)(mol)


def formats():
    """List all registered molecular file formats.

    :returns: List of FormatInfo objects.
    """
    return list(FormatRegistry.instance().formats())


__version__ = "0.5.0"

_install_exception_types(Error, FormatError, FileError)
%}
