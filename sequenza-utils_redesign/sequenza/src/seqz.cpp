#include "common.h"
#include "parsers.h"
#include <zlib.h>

#include <algorithm>
#include <array>
#include <cctype>
#include <cerrno>
#include <exception>
#include <cstring>
#include <dirent.h>
#include <string>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>

static char module_doc[] = "Native seqz compute kernel for sequenza-utils redesign";
static char do_seqz_doc[] = "Compute one seqz row from parsed normal/tumor pileup records";
static char binned_seqz_doc[] = "Bin seqz text rows into windowed seqz output";
static char raw_seqz_lines_doc[] = "Convert normal/tumor pileup iterators plus GC windows into raw seqz text rows";
static char build_gc_windows_doc[] = "Build GC windows for selected regions directly from a FASTA file";
static char cleanup_partition_outputs_doc[] = "Remove per-chromosome partition files for an output prefix";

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

struct BinnedRow {
    std::string raw;
    std::string chromosome;
    int position = 0;
    int depth_normal = 0;
    int depth_tumor = 0;
    double depth_ratio = 0.0;
    std::string genotype;
    double gc = 0.0;
    std::string alleles_tumor;
};

struct BinnedWindowState {
    std::string chromosome;
    int start = 0;
    long depth_normal_sum = 0;
    long depth_tumor_sum = 0;
    double depth_ratio_sum = 0.0;
    double gc_sum = 0.0;
    int row_count = 0;

    bool is_empty() const {
        return row_count == 0;
    }

    void reset() {
        chromosome.clear();
        start = 0;
        depth_normal_sum = 0;
        depth_tumor_sum = 0;
        depth_ratio_sum = 0.0;
        gc_sum = 0.0;
        row_count = 0;
    }
};

struct PileupRow {
    std::string chromosome;
    int position = 0;
    char ref = 'N';
    int depth = 0;
    std::string pileup;
    std::string quality;
};

struct GCData {
    std::string chromosome;
    std::vector<int> starts;
    std::vector<int> values;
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

bool unicode_to_string(PyObject* obj, std::string* out) {
    const char* text = PyUnicode_AsUTF8(obj);
    if (text == nullptr) {
        return false;
    }
    *out = text;
    return true;
}

std::string strip_trailing_newline(const std::string& line) {
    if (!line.empty() && line.back() == '\n') {
        return line.substr(0, line.size() - 1);
    }
    return line;
}

std::vector<std::string> split_tabs(const std::string& line) {
    std::vector<std::string> fields;
    std::string current;
    for (char ch : line) {
        if (ch == '\t') {
            fields.push_back(current);
            current.clear();
        } else {
            current.push_back(ch);
        }
    }
    fields.push_back(current);
    return fields;
}

std::string join_tabs(const std::vector<std::string>& fields) {
    if (fields.empty()) {
        return std::string();
    }
    std::string out = fields[0];
    for (size_t i = 1; i < fields.size(); ++i) {
        out.push_back('\t');
        out += fields[i];
    }
    return out;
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

bool pyobject_to_string(PyObject* obj, std::string* out) {
    PyObject* text = PyObject_Str(obj);
    if (text == nullptr) {
        return false;
    }
    bool ok = unicode_to_string(text, out);
    Py_DECREF(text);
    return ok;
}

bool rounded_to_string(double value, int digits, std::string* out) {
    PyObject* rounded = builtin_round(value, digits);
    if (rounded == nullptr) {
        return false;
    }
    bool ok = pyobject_to_string(rounded, out);
    Py_DECREF(rounded);
    return ok;
}

bool round_to_long(double value, int digits, long* out) {
    PyObject* rounded = builtin_round(value, digits);
    if (rounded == nullptr) {
        return false;
    }
    PyObject* as_long = PyNumber_Long(rounded);
    Py_DECREF(rounded);
    if (as_long == nullptr) {
        return false;
    }
    long converted = PyLong_AsLong(as_long);
    Py_DECREF(as_long);
    if (converted == -1 && PyErr_Occurred()) {
        return false;
    }
    *out = converted;
    return true;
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
    return unicode_to_string(obj, out);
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

bool parse_binned_row_text(const std::string& raw_line, BinnedRow* out) {
    out->raw = raw_line;
    std::vector<std::string> fields = split_tabs(strip_trailing_newline(raw_line));
    if (fields.size() != 14) {
        PyErr_Format(PyExc_ValueError,
                     "seqz row must have exactly 14 tab-separated fields (got %zu)",
                     fields.size());
        return false;
    }
    try {
        out->chromosome = fields[0];
        out->position = std::stoi(fields[1]);
        out->depth_normal = std::stoi(fields[3]);
        out->depth_tumor = std::stoi(fields[4]);
        out->depth_ratio = std::stod(fields[5]);
        out->genotype = fields[8];
        out->gc = std::stod(fields[9]);
        out->alleles_tumor = fields[12];
    } catch (const std::exception&) {
        PyErr_SetString(PyExc_ValueError, "failed to parse seqz row fields");
        return false;
    }
    return true;
}

bool parse_pileup_row_text(const std::string& raw_line, PileupRow* out) {
    std::vector<std::string> fields = split_tabs(strip_trailing_newline(raw_line));
    if (fields.size() != 6) {
        PyErr_Format(PyExc_ValueError,
                     "pileup row must have exactly 6 tab-separated fields (got %zu)",
                     fields.size());
        return false;
    }
    if (fields[2].empty()) {
        PyErr_SetString(PyExc_ValueError, "pileup reference base must not be empty");
        return false;
    }
    try {
        out->chromosome = fields[0];
        out->position = std::stoi(fields[1]);
        out->ref = static_cast<char>(std::toupper(
            static_cast<unsigned char>(fields[2][0])));
        out->depth = std::stoi(fields[3]);
        out->pileup = fields[4];
        out->quality = fields[5];
    } catch (const std::exception&) {
        PyErr_SetString(PyExc_ValueError, "failed to parse pileup row fields");
        return false;
    }
    return true;
}

bool parse_gc_data(PyObject* data_obj, GCData* out) {
    if (!PyTuple_Check(data_obj) || PyTuple_Size(data_obj) != 3) {
        PyErr_SetString(PyExc_TypeError,
                        "gc_data must be a 3-tuple: (chromosome, starts, values)");
        return false;
    }

    PyObject* chromosome_obj = PyObject_Str(PyTuple_GetItem(data_obj, 0));
    if (chromosome_obj == nullptr) {
        return false;
    }
    bool ok = unicode_to_string(chromosome_obj, &out->chromosome);
    Py_DECREF(chromosome_obj);
    if (!ok) {
        return false;
    }

    PyObject* starts_seq = PySequence_Fast(
        PyTuple_GetItem(data_obj, 1),
        "gc_data starts must be a sequence");
    PyObject* values_seq = PySequence_Fast(
        PyTuple_GetItem(data_obj, 2),
        "gc_data values must be a sequence");
    if (starts_seq == nullptr || values_seq == nullptr) {
        Py_XDECREF(starts_seq);
        Py_XDECREF(values_seq);
        return false;
    }

    Py_ssize_t starts_len = PySequence_Fast_GET_SIZE(starts_seq);
    Py_ssize_t values_len = PySequence_Fast_GET_SIZE(values_seq);
    if (starts_len != values_len) {
        Py_DECREF(starts_seq);
        Py_DECREF(values_seq);
        PyErr_SetString(PyExc_ValueError,
                        "gc_data starts and values must have equal length");
        return false;
    }

    out->starts.clear();
    out->values.clear();
    out->starts.reserve(static_cast<size_t>(starts_len));
    out->values.reserve(static_cast<size_t>(values_len));

    for (Py_ssize_t i = 0; i < starts_len; ++i) {
        int start = 0;
        int value = 0;
        if (!coerce_int(PySequence_Fast_GET_ITEM(starts_seq, i), &start) ||
            !coerce_int(PySequence_Fast_GET_ITEM(values_seq, i), &value)) {
            Py_DECREF(starts_seq);
            Py_DECREF(values_seq);
            return false;
        }
        out->starts.push_back(start);
        out->values.push_back(value);
    }

    Py_DECREF(starts_seq);
    Py_DECREF(values_seq);
    return true;
}

bool next_pileup_row(PyObject* iterator, PileupRow* out, bool* has_value) {
    PyObject* line_obj = PyIter_Next(iterator);
    if (line_obj == nullptr) {
        if (PyErr_Occurred()) {
            return false;
        }
        *has_value = false;
        return true;
    }

    std::string raw_line;
    bool ok = unicode_to_string(line_obj, &raw_line);
    Py_DECREF(line_obj);
    if (!ok) {
        return false;
    }
    if (!parse_pileup_row_text(raw_line, out)) {
        return false;
    }
    *has_value = true;
    return true;
}

int interval_relation(int position, int start, int end) {
    if (position < start) {
        return -1;
    }
    if (position >= end) {
        return 1;
    }
    return 0;
}

bool set_misc_error(const char* class_name, const std::string& message) {
    PyObject* misc_module = PyImport_ImportModule("sequenza.misc");
    if (misc_module == nullptr) {
        return false;
    }
    PyObject* exc_type = PyObject_GetAttrString(misc_module, class_name);
    Py_DECREF(misc_module);
    if (exc_type == nullptr) {
        return false;
    }
    PyErr_SetString(exc_type, message.c_str());
    Py_DECREF(exc_type);
    return false;
}

bool append_seqz_text_line(PyObject* out,
                           const std::string& chromosome,
                           int position,
                           PyObject* seqz_row) {
    PyObject* row_seq = PySequence_Fast(
        seqz_row,
        "seqz row must be a sequence");
    if (row_seq == nullptr) {
        return false;
    }

    std::string line = chromosome + "\t" + std::to_string(position);
    Py_ssize_t row_len = PySequence_Fast_GET_SIZE(row_seq);
    for (Py_ssize_t i = 0; i < row_len; ++i) {
        PyObject* item = PySequence_Fast_GET_ITEM(row_seq, i);
        PyObject* text = PyObject_Str(item);
        if (text == nullptr) {
            Py_DECREF(row_seq);
            return false;
        }
        const char* text_c = PyUnicode_AsUTF8(text);
        if (text_c == nullptr) {
            Py_DECREF(text);
            Py_DECREF(row_seq);
            return false;
        }
        line.push_back('\t');
        line += text_c;
        Py_DECREF(text);
    }
    Py_DECREF(row_seq);
    line.push_back('\n');
    return append_owned(
        out,
        PyUnicode_FromStringAndSize(line.c_str(), static_cast<Py_ssize_t>(line.size())));
}

bool append_py_int(PyObject* list_obj, int value) {
    return append_owned(list_obj, PyLong_FromLong(value));
}

PyObject* build_array_from_ints(const char* typecode,
                                const std::vector<int>& values) {
    PyObject* array_module = PyImport_ImportModule("array");
    if (array_module == nullptr) {
        return nullptr;
    }
    PyObject* array_ctor = PyObject_GetAttrString(array_module, "array");
    Py_DECREF(array_module);
    if (array_ctor == nullptr) {
        return nullptr;
    }
    PyObject* typecode_obj = PyUnicode_FromString(typecode);
    PyObject* values_list = PyList_New(0);
    if (typecode_obj == nullptr || values_list == nullptr) {
        Py_DECREF(array_ctor);
        Py_XDECREF(typecode_obj);
        Py_XDECREF(values_list);
        return nullptr;
    }
    for (int value : values) {
        if (!append_py_int(values_list, value)) {
            Py_DECREF(array_ctor);
            Py_DECREF(typecode_obj);
            Py_DECREF(values_list);
            return nullptr;
        }
    }
    PyObject* result = PyObject_CallFunctionObjArgs(
        array_ctor, typecode_obj, values_list, nullptr);
    Py_DECREF(array_ctor);
    Py_DECREF(typecode_obj);
    Py_DECREF(values_list);
    return result;
}

bool parse_region_queries(PyObject* regions_obj, std::vector<std::string>* out) {
    PyObject* region_seq = PySequence_Fast(
        regions_obj,
        "regions must be a sequence of RegionSpec-like objects");
    if (region_seq == nullptr) {
        return false;
    }

    Py_ssize_t region_len = PySequence_Fast_GET_SIZE(region_seq);
    out->clear();
    out->reserve(static_cast<size_t>(region_len));
    for (Py_ssize_t i = 0; i < region_len; ++i) {
        PyObject* region_obj = PySequence_Fast_GET_ITEM(region_seq, i);
        PyObject* query_obj = PyObject_GetAttrString(region_obj, "query");
        if (query_obj == nullptr) {
            Py_DECREF(region_seq);
            return false;
        }
        PyObject* query_text = PyObject_Str(query_obj);
        Py_DECREF(query_obj);
        if (query_text == nullptr) {
            Py_DECREF(region_seq);
            return false;
        }
        std::string query;
        bool ok = unicode_to_string(query_text, &query);
        Py_DECREF(query_text);
        if (!ok) {
            Py_DECREF(region_seq);
            return false;
        }
        out->push_back(query);
    }

    Py_DECREF(region_seq);
    return true;
}

int index_of_query(const std::vector<std::string>& queries,
                   const std::string& chromosome) {
    for (size_t i = 0; i < queries.size(); ++i) {
        if (queries[i] == chromosome) {
            return static_cast<int>(i);
        }
    }
    return -1;
}

double gc_percent_for_base(const std::string& chunk, char base) {
    int count = 0;
    for (char ch : chunk) {
        if (ch == base) {
            count += 1;
        }
    }
    return 100.0 * static_cast<double>(count) / static_cast<double>(chunk.size());
}

double n_percent(const std::string& chunk) {
    int count = 0;
    for (char ch : chunk) {
        if (ch == 'N') {
            count += 1;
        }
    }
    return 100.0 * static_cast<double>(count) / static_cast<double>(chunk.size());
}

bool flush_gc_windows(const std::string& chrom,
                      int* start,
                      std::string* buffer,
                      int window,
                      const std::vector<std::string>& needed,
                      std::vector<GCData>* gc_windows) {
    while (static_cast<int>(buffer->size()) >= window) {
        std::string chunk = buffer->substr(0, static_cast<size_t>(window));
        if (!chrom.empty()) {
            int idx = index_of_query(needed, chrom);
            if (idx >= 0 && n_percent(chunk) < 50.0) {
                long g_round = 0;
                long c_round = 0;
                if (!round_to_long(gc_percent_for_base(chunk, 'G'), 0, &g_round) ||
                    !round_to_long(gc_percent_for_base(chunk, 'C'), 0, &c_round)) {
                    return false;
                }
                (*gc_windows)[static_cast<size_t>(idx)].starts.push_back(*start);
                (*gc_windows)[static_cast<size_t>(idx)].values.push_back(
                    static_cast<int>(g_round + c_round));
            }
        }
        buffer->erase(0, static_cast<size_t>(window));
        *start += window;
    }
    return true;
}

bool gz_getline(gzFile handle, std::string* out) {
    out->clear();
    char buffer[65536];
    while (true) {
        char* res = gzgets(handle, buffer, static_cast<int>(sizeof(buffer)));
        if (res == nullptr) {
            if (out->empty()) {
                return false;
            }
            break;
        }
        out->append(res);
        if (!out->empty() && out->back() == '\n') {
            break;
        }
    }
    return true;
}

std::string dirname_of(const std::string& path) {
    size_t slash = path.find_last_of('/');
    if (slash == std::string::npos) {
        return ".";
    }
    if (slash == 0) {
        return "/";
    }
    return path.substr(0, slash);
}

std::string basename_of(const std::string& path) {
    size_t slash = path.find_last_of('/');
    if (slash == std::string::npos) {
        return path;
    }
    return path.substr(slash + 1);
}

bool row_is_variant(const BinnedRow& row) {
    return row.genotype == "het" || row.alleles_tumor != ".";
}

void append_row(BinnedWindowState* state, const BinnedRow& row) {
    if (state->is_empty()) {
        state->chromosome = row.chromosome;
        state->start = row.position;
    }
    state->depth_normal_sum += row.depth_normal;
    state->depth_tumor_sum += row.depth_tumor;
    state->depth_ratio_sum += row.depth_ratio;
    state->gc_sum += row.gc;
    state->row_count += 1;
}

bool should_start_new_window(const BinnedWindowState& state,
                             const BinnedRow& row,
                             int window) {
    if (state.is_empty()) {
        return false;
    }
    if (row.chromosome != state.chromosome) {
        return true;
    }
    return (row.position - state.start) > window;
}

PyObject* format_window_output(
    const BinnedWindowState& state,
    const std::vector<std::string>& buffered_variant_lines) {
    long avg_gc = 0;
    long avg_normal = 0;
    long avg_tumor = 0;
    std::string avg_ratio;
    if (!round_to_long(state.gc_sum / static_cast<double>(state.row_count), 0, &avg_gc) ||
        !round_to_long(state.depth_normal_sum / static_cast<double>(state.row_count), 0, &avg_normal) ||
        !round_to_long(state.depth_tumor_sum / static_cast<double>(state.row_count), 0, &avg_tumor) ||
        !rounded_to_string(state.depth_ratio_sum / static_cast<double>(state.row_count), 3, &avg_ratio)) {
        return nullptr;
    }

    std::string out = state.chromosome + "\t" +
                      std::to_string(state.start) + "\tN\t" +
                      std::to_string(avg_normal) + "\t" +
                      std::to_string(avg_tumor) + "\t" +
                      avg_ratio + "\t1.0\t0\thom\t" +
                      std::to_string(avg_gc) + "\t" +
                      std::to_string(state.row_count) + "\tN\t.\t0\n";

    for (const std::string& raw_variant : buffered_variant_lines) {
        std::vector<std::string> fields = split_tabs(strip_trailing_newline(raw_variant));
        if (fields.size() != 14) {
            PyErr_Format(PyExc_ValueError,
                         "variant seqz row must have exactly 14 tab-separated fields (got %zu)",
                         fields.size());
            return nullptr;
        }
        fields[9] = std::to_string(avg_gc);
        out += join_tabs(fields);
        out.push_back('\n');
    }

    return PyUnicode_FromStringAndSize(out.c_str(), static_cast<Py_ssize_t>(out.size()));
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

PyObject* do_seqz_from_input(const SeqzInput& input,
                             int depth_sum,
                             int qlimit,
                             double hom_t,
                             double het_t,
                             double het_f) {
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
    return do_seqz_from_input(input, depth_sum, qlimit, hom_t, het_t, het_f);
}

}  // namespace

static PyObject* module_binned_seqz(PyObject* module, PyObject* args, PyObject* kwargs) {
    (void)module;
    static char* kwlist[] = {
        (char*)"seqz_file",
        (char*)"window",
        nullptr,
    };

    PyObject* seqz_file = nullptr;
    int window = 0;
    if (!PyArg_ParseTupleAndKeywords(args, kwargs, "Oi", kwlist, &seqz_file, &window)) {
        return nullptr;
    }

    PyObject* input_iter = PyObject_GetIter(seqz_file);
    if (input_iter == nullptr) {
        return nullptr;
    }

    PyObject* out = PyList_New(0);
    if (out == nullptr) {
        Py_DECREF(input_iter);
        return nullptr;
    }

    BinnedWindowState state;
    std::vector<std::string> buffered_variant_lines;
    PyObject* line_obj = nullptr;
    while ((line_obj = PyIter_Next(input_iter)) != nullptr) {
        std::string raw_line;
        if (!unicode_to_string(line_obj, &raw_line)) {
            Py_DECREF(line_obj);
            Py_DECREF(input_iter);
            Py_DECREF(out);
            return nullptr;
        }

        if (raw_line.rfind("chromosome", 0) == 0) {
            if (!append_owned(out, new_ref(line_obj))) {
                Py_DECREF(line_obj);
                Py_DECREF(input_iter);
                Py_DECREF(out);
                return nullptr;
            }
            Py_DECREF(line_obj);
            continue;
        }

        BinnedRow row;
        if (!parse_binned_row_text(raw_line, &row)) {
            Py_DECREF(line_obj);
            Py_DECREF(input_iter);
            Py_DECREF(out);
            return nullptr;
        }

        if (row_is_variant(row)) {
            buffered_variant_lines.push_back(row.raw);
        }
        if (state.is_empty()) {
            state.chromosome = row.chromosome;
            state.start = row.position;
        }
        if (should_start_new_window(state, row, window)) {
            if (!append_owned(out, format_window_output(state, buffered_variant_lines))) {
                Py_DECREF(line_obj);
                Py_DECREF(input_iter);
                Py_DECREF(out);
                return nullptr;
            }
            buffered_variant_lines.clear();
            state.reset();
        }

        append_row(&state, row);
        Py_DECREF(line_obj);
    }

    Py_DECREF(input_iter);
    if (PyErr_Occurred()) {
        Py_DECREF(out);
        return nullptr;
    }

    if (!state.is_empty()) {
        if (!append_owned(out, format_window_output(state, buffered_variant_lines))) {
            Py_DECREF(out);
            return nullptr;
        }
    }

    return out;
}

static PyObject* module_raw_seqz_lines(PyObject* module, PyObject* args, PyObject* kwargs) {
    (void)module;
    static char* kwlist[] = {
        (char*)"normal_iter",
        (char*)"tumor_iter",
        (char*)"gc_data",
        (char*)"depth_sum",
        (char*)"qlimit",
        (char*)"hom_t",
        (char*)"het_t",
        (char*)"het_f",
        (char*)"gc_window",
        nullptr,
    };

    PyObject* normal_obj = nullptr;
    PyObject* tumor_obj = nullptr;
    PyObject* gc_data_obj = nullptr;
    int depth_sum = 20;
    int qlimit = 53;
    double hom_t = 0.85;
    double het_t = 0.35;
    double het_f = -0.1;
    int gc_window = 50;

    if (!PyArg_ParseTupleAndKeywords(args, kwargs, "OOO|iidddi", kwlist,
                                     &normal_obj, &tumor_obj, &gc_data_obj,
                                     &depth_sum, &qlimit, &hom_t,
                                     &het_t, &het_f, &gc_window)) {
        return nullptr;
    }

    PyObject* normal_iter = PyObject_GetIter(normal_obj);
    PyObject* tumor_iter = PyObject_GetIter(tumor_obj);
    if (normal_iter == nullptr || tumor_iter == nullptr) {
        Py_XDECREF(normal_iter);
        Py_XDECREF(tumor_iter);
        return nullptr;
    }

    GCData gc_data;
    if (!parse_gc_data(gc_data_obj, &gc_data)) {
        Py_DECREF(normal_iter);
        Py_DECREF(tumor_iter);
        return nullptr;
    }

    PyObject* out = PyList_New(0);
    if (out == nullptr) {
        Py_DECREF(normal_iter);
        Py_DECREF(tumor_iter);
        return nullptr;
    }

    PileupRow normal_row;
    PileupRow tumor_row;
    bool has_normal = false;
    bool has_tumor = false;
    if (!next_pileup_row(normal_iter, &normal_row, &has_normal) ||
        !next_pileup_row(tumor_iter, &tumor_row, &has_tumor)) {
        Py_DECREF(normal_iter);
        Py_DECREF(tumor_iter);
        Py_DECREF(out);
        return nullptr;
    }
    if (!has_normal || !has_tumor || gc_data.starts.empty()) {
        Py_DECREF(normal_iter);
        Py_DECREF(tumor_iter);
        return out;
    }

    for (size_t gc_idx = 0; gc_idx < gc_data.starts.size(); ++gc_idx) {
        int g_start = gc_data.starts[gc_idx];
        int g_end = g_start + gc_window;
        int g_value = gc_data.values[gc_idx];

        while (has_normal) {
            if (normal_row.chromosome != gc_data.chromosome) {
                set_misc_error(
                    "RegionSpecificationError",
                    "zip_coordinates expects normal pileup rows only from " +
                    gc_data.chromosome + "; saw " + normal_row.chromosome);
                Py_DECREF(normal_iter);
                Py_DECREF(tumor_iter);
                Py_DECREF(out);
                return nullptr;
            }

            int normal_vs_gc = interval_relation(normal_row.position, g_start, g_end);
            if (normal_vs_gc < 0) {
                if (!next_pileup_row(normal_iter, &normal_row, &has_normal)) {
                    Py_DECREF(normal_iter);
                    Py_DECREF(tumor_iter);
                    Py_DECREF(out);
                    return nullptr;
                }
                continue;
            }
            if (normal_vs_gc > 0) {
                break;
            }

            while (has_tumor) {
                if (tumor_row.chromosome != gc_data.chromosome) {
                    set_misc_error(
                        "RegionSpecificationError",
                        "zip_coordinates expects tumor pileup rows only from " +
                        gc_data.chromosome + "; saw " + tumor_row.chromosome);
                    Py_DECREF(normal_iter);
                    Py_DECREF(tumor_iter);
                    Py_DECREF(out);
                    return nullptr;
                }

                int normal_vs_tumor = interval_relation(
                    normal_row.position,
                    tumor_row.position,
                    tumor_row.position + 1);
                if (normal_vs_tumor > 0) {
                    if (!next_pileup_row(tumor_iter, &tumor_row, &has_tumor)) {
                        Py_DECREF(normal_iter);
                        Py_DECREF(tumor_iter);
                        Py_DECREF(out);
                        return nullptr;
                    }
                    continue;
                }
                if (normal_vs_tumor < 0) {
                    break;
                }

                PyObject* gc_obj = PyLong_FromLong(g_value);
                if (gc_obj == nullptr) {
                    Py_DECREF(normal_iter);
                    Py_DECREF(tumor_iter);
                    Py_DECREF(out);
                    return nullptr;
                }

                SeqzInput input;
                input.ref = normal_row.ref;
                input.normal_depth = normal_row.depth;
                input.tumor_depth = tumor_row.depth;
                input.normal_pileup = normal_row.pileup;
                input.normal_quality = normal_row.quality;
                input.tumor_pileup = tumor_row.pileup;
                input.tumor_quality = tumor_row.quality;
                input.gc = gc_obj;

                PyObject* seqz_row = do_seqz_from_input(
                    input, depth_sum, qlimit, hom_t, het_t, het_f);
                Py_DECREF(gc_obj);
                if (seqz_row == nullptr) {
                    Py_DECREF(normal_iter);
                    Py_DECREF(tumor_iter);
                    Py_DECREF(out);
                    return nullptr;
                }
                if (seqz_row != Py_None &&
                    !append_seqz_text_line(
                        out,
                        normal_row.chromosome,
                        normal_row.position,
                        seqz_row)) {
                    Py_DECREF(seqz_row);
                    Py_DECREF(normal_iter);
                    Py_DECREF(tumor_iter);
                    Py_DECREF(out);
                    return nullptr;
                }
                Py_DECREF(seqz_row);
                break;
            }

            if (!has_tumor) {
                Py_DECREF(normal_iter);
                Py_DECREF(tumor_iter);
                return out;
            }
            if (!next_pileup_row(normal_iter, &normal_row, &has_normal)) {
                Py_DECREF(normal_iter);
                Py_DECREF(tumor_iter);
                Py_DECREF(out);
                return nullptr;
            }
        }

        if (!has_normal) {
            break;
        }
    }

    Py_DECREF(normal_iter);
    Py_DECREF(tumor_iter);
    return out;
}

static PyObject* module_build_gc_windows_for_regions(PyObject* module, PyObject* args, PyObject* kwargs) {
    (void)module;
    static char* kwlist[] = {
        (char*)"reference",
        (char*)"window",
        (char*)"regions",
        nullptr,
    };

    const char* reference_path = nullptr;
    int window = 0;
    PyObject* regions_obj = nullptr;
    if (!PyArg_ParseTupleAndKeywords(args, kwargs, "siO", kwlist,
                                     &reference_path, &window, &regions_obj)) {
        return nullptr;
    }

    std::vector<std::string> needed;
    if (!parse_region_queries(regions_obj, &needed)) {
        return nullptr;
    }

    std::vector<GCData> gc_windows(needed.size());
    for (size_t i = 0; i < needed.size(); ++i) {
        gc_windows[i].chromosome = needed[i];
    }

    gzFile fasta = gzopen(reference_path, "rb");
    if (fasta == nullptr) {
        PyErr_Format(PyExc_OSError,
                     "failed to open FASTA: %s",
                     reference_path);
        return nullptr;
    }

    std::string chrom;
    int start = 1;
    std::string buffer;
    std::string raw_line;
    while (gz_getline(fasta, &raw_line)) {
        std::string line = strip_trailing_newline(raw_line);
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        if (line.empty()) {
            continue;
        }
        if (line[0] == '>') {
            if (!flush_gc_windows(chrom, &start, &buffer, window, needed, &gc_windows)) {
                gzclose(fasta);
                return nullptr;
            }
            size_t header_end = line.find_first_of(" \t", 1);
            chrom = line.substr(1, header_end == std::string::npos
                                   ? std::string::npos
                                   : header_end - 1);
            start = 1;
            buffer.clear();
            continue;
        }
        for (char& ch : line) {
            ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
        }
        buffer += line;
        if (!flush_gc_windows(chrom, &start, &buffer, window, needed, &gc_windows)) {
            gzclose(fasta);
            return nullptr;
        }
    }
    gzclose(fasta);

    std::vector<std::string> missing;
    PyObject* out = PyDict_New();
    if (out == nullptr) {
        return nullptr;
    }
    for (const GCData& gc_data : gc_windows) {
        if (gc_data.starts.empty()) {
            missing.push_back(gc_data.chromosome);
            continue;
        }
        PyObject* starts_array = build_array_from_ints("I", gc_data.starts);
        PyObject* values_array = build_array_from_ints("B", gc_data.values);
        PyObject* value_tuple = nullptr;
        if (starts_array != nullptr && values_array != nullptr) {
            value_tuple = PyTuple_New(2);
        }
        if (starts_array == nullptr || values_array == nullptr || value_tuple == nullptr) {
            Py_XDECREF(starts_array);
            Py_XDECREF(values_array);
            Py_XDECREF(value_tuple);
            Py_DECREF(out);
            return nullptr;
        }
        PyTuple_SET_ITEM(value_tuple, 0, starts_array);
        PyTuple_SET_ITEM(value_tuple, 1, values_array);
        if (PyDict_SetItemString(out, gc_data.chromosome.c_str(), value_tuple) != 0) {
            Py_DECREF(value_tuple);
            Py_DECREF(out);
            return nullptr;
        }
        Py_DECREF(value_tuple);
    }

    if (!missing.empty()) {
        std::sort(missing.begin(), missing.end());
        std::string message = "Missing GC windows for chromosomes from FASTA: ";
        for (size_t i = 0; i < missing.size(); ++i) {
            if (i != 0) {
                message += ", ";
            }
            message += missing[i];
        }
        Py_DECREF(out);
        set_misc_error("GCWindowError", message);
        return nullptr;
    }

    return out;
}

static PyObject* module_cleanup_partition_outputs(PyObject* module, PyObject* args, PyObject* kwargs) {
    (void)module;
    static char* kwlist[] = {
        (char*)"prefix",
        nullptr,
    };

    const char* prefix_c = nullptr;
    if (!PyArg_ParseTupleAndKeywords(args, kwargs, "s", kwlist, &prefix_c)) {
        return nullptr;
    }

    std::string prefix(prefix_c);
    std::string out_dir = dirname_of(prefix);
    std::string base = basename_of(prefix) + "_chr";

    struct stat out_dir_stat;
    if (stat(out_dir.c_str(), &out_dir_stat) != 0) {
        if (errno == ENOENT) {
            Py_RETURN_NONE;
        }
        return PyErr_SetFromErrnoWithFilename(PyExc_OSError, out_dir.c_str());
    }
    if (!S_ISDIR(out_dir_stat.st_mode)) {
        Py_RETURN_NONE;
    }

    DIR* dir = opendir(out_dir.c_str());
    if (dir == nullptr) {
        return PyErr_SetFromErrnoWithFilename(PyExc_OSError, out_dir.c_str());
    }

    errno = 0;
    while (true) {
        struct dirent* entry = readdir(dir);
        if (entry == nullptr) {
            if (errno != 0) {
                int saved_errno = errno;
                closedir(dir);
                errno = saved_errno;
                return PyErr_SetFromErrnoWithFilename(PyExc_OSError, out_dir.c_str());
            }
            break;
        }

        std::string name(entry->d_name);
        if (name.compare(0, base.size(), base) != 0) {
            continue;
        }

        std::string path = out_dir;
        if (!path.empty() && path.back() != '/') {
            path.push_back('/');
        }
        path += name;

        struct stat path_stat;
        if (stat(path.c_str(), &path_stat) != 0) {
            if (errno == ENOENT) {
                continue;
            }
            int saved_errno = errno;
            closedir(dir);
            errno = saved_errno;
            return PyErr_SetFromErrnoWithFilename(PyExc_OSError, path.c_str());
        }
        if (!S_ISREG(path_stat.st_mode)) {
            continue;
        }
        if (unlink(path.c_str()) != 0 && errno != ENOENT) {
            int saved_errno = errno;
            closedir(dir);
            errno = saved_errno;
            return PyErr_SetFromErrnoWithFilename(PyExc_OSError, path.c_str());
        }
    }

    closedir(dir);
    Py_RETURN_NONE;
}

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
        "cleanup_partition_outputs",
        (PyCFunction)module_cleanup_partition_outputs,
        METH_VARARGS | METH_KEYWORDS,
        cleanup_partition_outputs_doc,
    },
    {
        "build_gc_windows_for_regions",
        (PyCFunction)module_build_gc_windows_for_regions,
        METH_VARARGS | METH_KEYWORDS,
        build_gc_windows_doc,
    },
    {
        "raw_seqz_lines",
        (PyCFunction)module_raw_seqz_lines,
        METH_VARARGS | METH_KEYWORDS,
        raw_seqz_lines_doc,
    },
    {
        "binned_seqz",
        (PyCFunction)module_binned_seqz,
        METH_VARARGS | METH_KEYWORDS,
        binned_seqz_doc,
    },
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
