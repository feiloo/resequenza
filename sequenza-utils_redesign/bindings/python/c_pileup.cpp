#include "common.h"
#include "parsers.h"
#include <string.h>

static char module_doc[] = "This is a simple, module "
    "wrapping a C++ pileup parser";
static char pileup_doc[] = "This function parse the quality and "
    "pileup string to return a python dictionary";

static PyObject *main_parser(PyObject *module, PyObject *args,
    PyObject *kwargs) {

    static char *kwlist[] = {
        (char *)"pileup",
        (char *)"quality",
        (char *)"depth",
        (char *)"reference",
        (char *)"qlimit",
        (char *)"noend",
        (char *)"nostart",
        NULL
    };

    int nucleot_list[4] = {0, 0, 0, 0};
    int strand_list[4]  = {0, 0, 0, 0};

    PyObject *ret = NULL;
    PyObject *z_list = NULL;

    char* quality;
    char* pileup;
    const char* validation_error;


    char reference;
    int reference_i, depth, qlimit, noend, nostart, i;
    depth     = 0;
    reference = 'N';
    reference_i = (int)'N';
    qlimit    = 53;
    nostart   = 0;
    noend     = 0;
    #if PY_MAJOR_VERSION >= 3
        if (! PyArg_ParseTupleAndKeywords(args, kwargs, "ssiC|iii", kwlist,
            &pileup, &quality, &depth, &reference_i, &qlimit,
            &noend, &nostart)) {
            goto except;
        }
    #else
        if (! PyArg_ParseTupleAndKeywords(args, kwargs, "ssic|iii", kwlist,
            &pileup, &quality, &depth, &reference, &qlimit,
            &noend, &nostart)) {
            goto except;
        }
    #endif

    #if PY_MAJOR_VERSION >= 3
        if (reference_i < 0 || reference_i > 255) {
            PyErr_SetString(PyExc_ValueError,
                "reference must be a single-byte nucleotide character");
            goto except;
        }
        reference = (char)reference_i;
    #endif

    validation_error = pileup_validate(pileup, strlen(pileup),
        quality, strlen(quality), depth);
    if (validation_error != NULL) {
        PyErr_SetString(PyExc_ValueError, validation_error);
        goto except;
    }

    ret = PyDict_New(); // new reference
    if (!ret || !PyDict_Check(ret)) {
        goto except;
    }

    z_list = PyList_New(4);
    if (!z_list || !PyList_Check(z_list)) {
        goto except;
    }


    pileup_parse(nucleot_list, strand_list, pileup, quality, depth,
        reference, qlimit, noend, nostart);


    for(i = 0; i < 4; ++i){
        PyList_SetItem(z_list, i, Py_BuildValue("i", strand_list[i]));
    }

    PyDict_SetItemString(ret, "A",
        Py_BuildValue("i", nucleot_list[0]));
    PyDict_SetItemString(ret, "C",
        Py_BuildValue("i", nucleot_list[1]));
    PyDict_SetItemString(ret, "G",
        Py_BuildValue("i", nucleot_list[2]));
    PyDict_SetItemString(ret, "T",
        Py_BuildValue("i", nucleot_list[3]));
    PyDict_SetItemString(ret, "Z", z_list);

    Py_DECREF(z_list);


    assert(! PyErr_Occurred());
    goto finally;
except:
    Py_XDECREF(z_list);
    Py_XDECREF(ret);
    ret = NULL;
finally:
    return ret;
}

static PyMethodDef module_methods[] = {
    {
        "acgt",
        (PyCFunction)main_parser,
        METH_VARARGS | METH_KEYWORDS,
        pileup_doc
    },
    {
        NULL,
        NULL,
        0,
        NULL
    }
};


MOD_INIT(c_pileup)
{
    PyObject *m;

    MOD_DEF(m, "c_pileup", module_doc,
            module_methods)

    if (m == NULL)
        return MOD_ERROR_VAL;

    return MOD_SUCCESS_VAL(m);
}
