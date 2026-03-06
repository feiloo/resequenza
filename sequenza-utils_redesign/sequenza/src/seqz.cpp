#include "common.h"
#include "parsers.h"

#include <algorithm>
#include <array>
#include <string>

static char module_doc[] = "Native seqz compute kernel for sequenza-utils redesign";
static char do_seqz_doc[] = "Compute one seqz row from parsed normal/tumor pileup records";

namespace {

constexpr std::array<char, 4> BASES = {'A', 'C', 'G', 'T'};

struct SeqzInput {
    char ref = 'N';
    int normal_depth = 0;
    int tumor_depth = 0;
    std::string normal_pileup;
    std::string normal_quality;
    std::string tumor_pileup;
    std::string tumor_quality;
    PyObject* gc = nullptr;  // borrowed
};

struct SampleCounts {
    std::array<int, 4> counts = {0, 0, 0, 0};
    std::array<int, 4> strand = {0, 0, 0, 0};
    int sum = 0;
};

PyObject* new_ref(PyObject* obj) {
    Py_INCREF(obj);
    return obj;
}

bool append_owned(PyObject* list_obj, PyObject* item) {
    if (item == nullptr) {
        return false;
    }
    int rc = PyList_Append(list_obj, item);
    Py_DECREF(item);
    return rc == 0;
}

PyObject* builtin_round(double value, int digits) {
    PyObject* builtins = PyEval_GetBuiltins();  // borrowed dict
    PyObject* round_fn = PyDict_GetItemString(builtins, "round");  // borrowed
    if (round_fn == nullptr) {
        PyErr_SetString(PyExc_RuntimeError, "builtins.round is unavailable");
        return nullptr;
    }
    PyObject* py_value = PyFloat_FromDouble(value);
    PyObject* py_digits = PyLong_FromLong(digits);
    if (py_value == nullptr || py_digits == nullptr) {
        Py_XDECREF(py_value);
        Py_XDECREF(py_digits);
        return nullptr;
    }
    PyObject* result = PyObject_CallFunctionObjArgs(round_fn, py_value, py_digits, nullptr);
    Py_DECREF(py_value);
    Py_DECREF(py_digits);
    return result;
}

PyObject* format_fixed_3(double value) {
    PyObject* fmt = PyUnicode_FromString("%.3f");
    PyObject* arg = PyTuple_New(1);
    PyObject* py_value = PyFloat_FromDouble(value);
    if (fmt == nullptr || arg == nullptr || py_value == nullptr) {
        Py_XDECREF(fmt);
        Py_XDECREF(arg);
        Py_XDECREF(py_value);
        return nullptr;
    }
    PyTuple_SET_ITEM(arg, 0, py_value);
    PyObject* result = PyUnicode_Format(fmt, arg);
    Py_DECREF(fmt);
    Py_DECREF(arg);
    return result;
}

PyObject* base_plus_rounded(char base, double value) {
    PyObject* rounded = builtin_round(value, 3);
    if (rounded == nullptr) {
        return nullptr;
    }
    PyObject* rounded_text = PyObject_Str(rounded);
    Py_DECREF(rounded);
    if (rounded_text == nullptr) {
        return nullptr;
    }
    PyObject* base_text = PyUnicode_FromFormat("%c", base);
    if (base_text == nullptr) {
        Py_DECREF(rounded_text);
        return nullptr;
    }
    PyObject* result = PyUnicode_Concat(base_text, rounded_text);
    Py_DECREF(base_text);
    Py_DECREF(rounded_text);
    return result;
}

PyObject* join_with_colon(PyObject* parts) {
    PyObject* sep = PyUnicode_FromString(":");
    if (sep == nullptr) {
        return nullptr;
    }
    PyObject* result = PyUnicode_Join(sep, parts);
    Py_DECREF(sep);
    return result;
}

bool coerce_int(PyObject* obj, int* out) {
    PyObject* value = PyNumber_Long(obj);
    if (value == nullptr) {
        return false;
    }
    long converted = PyLong_AsLong(value);
    Py_DECREF(value);
    if (converted == -1 && PyErr_Occurred()) {
        return false;
    }
    *out = static_cast<int>(converted);
    return true;
}

bool parse_pileup_text(PyObject* obj, std::string* out) {
    const char* text = PyUnicode_AsUTF8(obj);
    if (text == nullptr) {
        return false;
    }
    *out = text;
    return true;
}

bool parse_input(PyObject* data_obj, SeqzInput* out) {
    if (!PyTuple_Check(data_obj) || PyTuple_Size(data_obj) != 3) {
        PyErr_SetString(PyExc_TypeError,
                        "data must be a 3-tuple: (normal_record, tumor_record, gc)");
        return false;
    }

    PyObject* normal_record = PyTuple_GetItem(data_obj, 0);  // borrowed
    PyObject* tumor_record = PyTuple_GetItem(data_obj, 1);    // borrowed
    out->gc = PyTuple_GetItem(data_obj, 2);                   // borrowed

    if (!PyTuple_Check(normal_record) || PyTuple_Size(normal_record) != 4) {
        PyErr_SetString(PyExc_TypeError,
                        "normal_record must be a 4-tuple: (ref, depth, pileup, quality)");
        return false;
    }
    if (!PyTuple_Check(tumor_record) || PyTuple_Size(tumor_record) != 4) {
        PyErr_SetString(PyExc_TypeError,
                        "tumor_record must be a 4-tuple: (ref, depth, pileup, quality)");
        return false;
    }

    PyObject* ref_text = PyObject_Str(PyTuple_GetItem(normal_record, 0));
    if (ref_text == nullptr) {
        return false;
    }
    PyObject* ref_upper = PyObject_CallMethod(ref_text, "upper", nullptr);
    Py_DECREF(ref_text);
    if (ref_upper == nullptr) {
        return false;
    }
    const char* ref_c = PyUnicode_AsUTF8(ref_upper);
    if (ref_c == nullptr) {
        Py_DECREF(ref_upper);
        return false;
    }
    if (ref_c[0] == '\0') {
        Py_DECREF(ref_upper);
        PyErr_SetString(PyExc_ValueError, "reference base must not be empty");
        return false;
    }
    out->ref = ref_c[0];
    Py_DECREF(ref_upper);

    if (!coerce_int(PyTuple_GetItem(normal_record, 1), &out->normal_depth)) {
        return false;
    }
    if (!coerce_int(PyTuple_GetItem(tumor_record, 1), &out->tumor_depth)) {
        return false;
    }

    if (!parse_pileup_text(PyTuple_GetItem(normal_record, 2), &out->normal_pileup)) {
        return false;
    }
    if (!parse_pileup_text(PyTuple_GetItem(normal_record, 3), &out->normal_quality)) {
        return false;
    }
    if (!parse_pileup_text(PyTuple_GetItem(tumor_record, 2), &out->tumor_pileup)) {
        return false;
    }
    if (!parse_pileup_text(PyTuple_GetItem(tumor_record, 3), &out->tumor_quality)) {
        return false;
    }

    return true;
}

void parse_counts(const std::string& pileup_text,
                  const std::string& quality_text,
                  int depth,
                  char ref,
                  int qlimit,
                  SampleCounts* out) {
    int nucleotides[4] = {0, 0, 0, 0};
    int strands[4] = {0, 0, 0, 0};

    std::string pileup = pileup_text;
    std::string quality = quality_text;
    char* pileup_ptr = pileup.empty() ? nullptr : &pileup[0];
    char* quality_ptr = quality.empty() ? nullptr : &quality[0];

    pileup_parse(nucleotides, strands, pileup_ptr, quality_ptr,
                 depth, ref, qlimit, 0, 0);

    out->sum = 0;
    for (int i = 0; i < 4; ++i) {
        out->counts[i] = nucleotides[i];
        out->strand[i] = strands[i];
        out->sum += nucleotides[i];
    }
}

int first_index_of(const std::array<double, 4>& values, double target, int skip = -1) {
    for (int i = 0; i < 4; ++i) {
        if (i == skip) {
            continue;
        }
        if (values[i] == target) {
            return i;
        }
    }
    return -1;
}

PyObject* build_homoz_output(const SampleCounts& normal,
                             const SampleCounts& tumor,
                             const std::array<double, 4>& tumor_freq,
                             int allele_index,
                             int normal_depth,
                             int tumor_depth,
                             char ref,
                             PyObject* gc) {
    PyObject* no_zero_parts = PyList_New(0);
    PyObject* strand_parts = PyList_New(0);
    if (no_zero_parts == nullptr || strand_parts == nullptr) {
        Py_XDECREF(no_zero_parts);
        Py_XDECREF(strand_parts);
        return nullptr;
    }

    for (int i = 0; i < 4; ++i) {
        if (i == allele_index || tumor_freq[i] <= 0.0 || normal.counts[i] != 0) {
            continue;
        }
        if (!append_owned(no_zero_parts, base_plus_rounded(BASES[i], tumor_freq[i]))) {
            Py_DECREF(no_zero_parts);
            Py_DECREF(strand_parts);
            return nullptr;
        }
        double strand_ratio = static_cast<double>(tumor.strand[i]) /
                              static_cast<double>(tumor.counts[i]);
        if (!append_owned(strand_parts, base_plus_rounded(BASES[i], strand_ratio))) {
            Py_DECREF(no_zero_parts);
            Py_DECREF(strand_parts);
            return nullptr;
        }
    }

    PyObject* no_zero_bases = nullptr;
    PyObject* strands_bases = nullptr;
    if (PyList_Size(no_zero_parts) == 0) {
        no_zero_bases = PyUnicode_FromString(".");
        strands_bases = PyUnicode_FromString("0");
    } else {
        no_zero_bases = join_with_colon(no_zero_parts);
        strands_bases = join_with_colon(strand_parts);
    }
    Py_DECREF(no_zero_parts);
    Py_DECREF(strand_parts);
    if (no_zero_bases == nullptr || strands_bases == nullptr) {
        Py_XDECREF(no_zero_bases);
        Py_XDECREF(strands_bases);
        return nullptr;
    }

    PyObject* out = PyList_New(0);
    if (out == nullptr) {
        Py_DECREF(no_zero_bases);
        Py_DECREF(strands_bases);
        return nullptr;
    }

    bool ok =
        append_owned(out, PyUnicode_FromFormat("%c", ref)) &&
        append_owned(out, PyLong_FromLong(normal_depth)) &&
        append_owned(out, PyLong_FromLong(tumor_depth)) &&
        append_owned(out, builtin_round(static_cast<double>(tumor_depth) /
                                        static_cast<double>(normal_depth), 3)) &&
        append_owned(out, builtin_round(tumor_freq[allele_index], 3)) &&
        append_owned(out, PyLong_FromLong(0)) &&
        append_owned(out, PyUnicode_FromString("hom")) &&
        append_owned(out, new_ref(gc)) &&
        append_owned(out, PyLong_FromLong(tumor.sum)) &&
        append_owned(out, PyUnicode_FromFormat("%c", BASES[allele_index])) &&
        append_owned(out, no_zero_bases) &&
        append_owned(out, strands_bases);

    if (!ok) {
        Py_DECREF(out);
        return nullptr;
    }
    return out;
}

PyObject* build_heteroz_output(const std::array<double, 4>& tumor_freq,
                               int allele_a,
                               int allele_b,
                               int normal_depth,
                               int tumor_depth,
                               int sum_tumor,
                               char ref,
                               PyObject* gc) {
    if (tumor_freq[allele_a] < tumor_freq[allele_b]) {
        std::swap(allele_a, allele_b);
    }

    double af = std::max(tumor_freq[allele_a], tumor_freq[allele_b]);
    double bf = std::min(tumor_freq[allele_a], tumor_freq[allele_b]);
    char genotype_chars[3] = {BASES[allele_a], BASES[allele_b], '\0'};

    PyObject* out = PyList_New(0);
    if (out == nullptr) {
        return nullptr;
    }

    bool ok =
        append_owned(out, PyUnicode_FromFormat("%c", ref)) &&
        append_owned(out, PyLong_FromLong(normal_depth)) &&
        append_owned(out, PyLong_FromLong(tumor_depth)) &&
        append_owned(out, format_fixed_3(static_cast<double>(tumor_depth) /
                                         static_cast<double>(normal_depth))) &&
        append_owned(out, builtin_round(af, 3)) &&
        append_owned(out, builtin_round(bf, 3)) &&
        append_owned(out, PyUnicode_FromString("het")) &&
        append_owned(out, new_ref(gc)) &&
        append_owned(out, PyLong_FromLong(sum_tumor)) &&
        append_owned(out, PyUnicode_FromString(genotype_chars)) &&
        append_owned(out, PyUnicode_FromString(".")) &&
        append_owned(out, PyUnicode_FromString("0"));

    if (!ok) {
        Py_DECREF(out);
        return nullptr;
    }
    return out;
}

PyObject* do_seqz_impl(PyObject* data_obj,
                       int depth_sum,
                       int qlimit,
                       double hom_t,
                       double het_t,
                       double het_f) {
    SeqzInput input;
    if (!parse_input(data_obj, &input)) {
        return nullptr;
    }

    if (input.normal_depth + input.tumor_depth < depth_sum) {
        Py_RETURN_NONE;
    }

    SampleCounts normal;
    SampleCounts tumor;
    parse_counts(input.normal_pileup, input.normal_quality,
                 input.normal_depth, input.ref, qlimit, &normal);
    parse_counts(input.tumor_pileup, input.tumor_quality,
                 input.tumor_depth, input.ref, qlimit, &tumor);

    if (normal.sum <= 0 || tumor.sum <= 0) {
        Py_RETURN_NONE;
    }

    std::array<double, 4> normal_freq = {0.0, 0.0, 0.0, 0.0};
    std::array<double, 4> tumor_freq = {0.0, 0.0, 0.0, 0.0};
    for (int i = 0; i < 4; ++i) {
        normal_freq[i] = static_cast<double>(normal.counts[i]) /
                         static_cast<double>(normal.sum);
        tumor_freq[i] = static_cast<double>(tumor.counts[i]) /
                        static_cast<double>(tumor.sum);
    }

    std::array<double, 4> sorted_normal = normal_freq;
    std::sort(sorted_normal.begin(), sorted_normal.end(), std::greater<double>());
    double major = sorted_normal[0];
    double minor = sorted_normal[1];
    int allele_a = first_index_of(normal_freq, major);
    if (allele_a < 0) {
        Py_RETURN_NONE;
    }

    int allele_b = -1;
    if (major < hom_t && minor >= het_t) {
        allele_b = first_index_of(normal_freq, minor, allele_a);
        if (allele_b >= 0) {
            double alt_fw_freq = static_cast<double>(normal.strand[allele_b]) /
                                 static_cast<double>(normal.counts[allele_b]);
            if (!(het_f < alt_fw_freq && alt_fw_freq < (1.0 - het_f))) {
                allele_b = -1;
            }
        }
    }

    if (allele_b < 0) {
        return build_homoz_output(normal, tumor, tumor_freq, allele_a,
                                  input.normal_depth, input.tumor_depth,
                                  input.ref, input.gc);
    }
    return build_heteroz_output(tumor_freq, allele_a, allele_b,
                                input.normal_depth, input.tumor_depth,
                                tumor.sum, input.ref, input.gc);
}

}  // namespace

static PyObject* module_do_seqz(PyObject* module, PyObject* args, PyObject* kwargs) {
    (void)module;
    static char* kwlist[] = {
        (char*)"data",
        (char*)"depth_sum",
        (char*)"qlimit",
        (char*)"hom_t",
        (char*)"het_t",
        (char*)"het_f",
        nullptr,
    };

    PyObject* data_obj = nullptr;
    int depth_sum = 20;
    int qlimit = 53;
    double hom_t = 0.85;
    double het_t = 0.35;
    double het_f = -0.1;

    if (!PyArg_ParseTupleAndKeywords(args, kwargs, "O|iiddd", kwlist,
                                     &data_obj, &depth_sum, &qlimit,
                                     &hom_t, &het_t, &het_f)) {
        return nullptr;
    }
    return do_seqz_impl(data_obj, depth_sum, qlimit, hom_t, het_t, het_f);
}

static PyMethodDef module_methods[] = {
    {
        "do_seqz",
        (PyCFunction)module_do_seqz,
        METH_VARARGS | METH_KEYWORDS,
        do_seqz_doc,
    },
    {nullptr, nullptr, 0, nullptr},
};

MOD_INIT(c_seqz) {
    PyObject* m;
    MOD_DEF(m, "c_seqz", module_doc, module_methods)
    if (m == nullptr) {
        return MOD_ERROR_VAL;
    }
    return MOD_SUCCESS_VAL(m);
}
