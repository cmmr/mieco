// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Python's binding of mieco's core (src/core/mieco_api.h; plans/core_call.md,
// "Python, as built"). It is thin: nodes as nested tuples to nodes and back,
// and the call with its lock, warnings, interrupts and errors. What makes a
// node of an array, a data frame or a sparse matrix is Python code
// (_convert.py).
//
// A node is the tuple (type, values, attributes):
//
//   type        MI_T_*
//   values      None for a null; for a logical, an integer or a double, on
//               the way in anything with the buffer protocol that is one
//               contiguous block (int32 or float64), which is not copied, and
//               on the way out a bytearray, for numpy.frombuffer(); a list of
//               str or None for strings, formulas and calls; a list of nodes
//               for a list; a capsule for a dataset, which the core frees when
//               the last reference to it goes
//   attributes  a dict of nodes, in R's order, or None
//
// The stable ABI of Python 3.9, so one build serves every later version. It
// has the buffer protocol only as PyObject_AsReadBuffer() (Py_buffer and
// PyObject_GetBuffer() joined it in 3.11). That function gives an address and
// lets go of the buffer at once, so a memoryview, which holds the buffer, is
// kept until the call is over.

#define PY_SSIZE_T_CLEAN
#include <Python.h>

#include "mieco_core.h"
#include "mieco_api.h"
#include "cpus.h"
#include "figure.h"

#include <time.h>   // clock_gettime

// Python 3.13's headers no longer declare it; the stable ABI keeps it.
PyAPI_FUNC(int) PyObject_AsReadBuffer(PyObject *obj, const void **buffer, Py_ssize_t *len);

#if defined(__GNUC__) || defined(__clang__)
#  pragma GCC diagnostic ignored "-Wdeprecated-declarations"
#endif

#if defined(__STDC_VERSION__) && __STDC_VERSION__ >= 201112L && !defined(__STDC_NO_THREADS__)
#  define THREAD_LOCAL _Thread_local
#else
#  define THREAD_LOCAL __thread
#endif


//======================================================
// The state of a call: the thread's own, so that calls
// from several threads can't meet in it.
//======================================================
typedef struct {
  int     message;      // 1: a message; 0: a warning.
  char   *text;
  char   *cls;          // R's class of the condition, or NULL.
  char  **samples;      // Those a warning is about; NULL: a missing name.
  size_t  n_samples;
  mi_pool *pool;        // Or all that the condition has beside its text, as a
  mi_node *fields;      // list (mi_condition_fields()), in a pool of its own.
} said_t;

typedef struct {
  PyThreadState   *tstate;       // The caller's, while it hasn't the GIL.
  int              interrupted;  // A signal's handler raised an exception.
  struct timespec  next;         // When to look for signals again.
  said_t          *said;         // malloc()ed, as they came.
  size_t           n_said;
} call_state_t;

static THREAD_LOCAL call_state_t *current = NULL;

// Python looks at signals only in its main thread and with the GIL. A
// kernel may ask thousands of times a second, and each time another thread
// may hold the GIL for 5 ms, so it is asked for 20 times a second at most.
static int look_for_signals (void) {
  call_state_t *st = current;
  if (!st) return 0;
  if (st->interrupted) return 1;   // The exception is waiting.

  struct timespec now;
  clock_gettime(CLOCK_MONOTONIC, &now);
  if (now.tv_sec < st->next.tv_sec || (now.tv_sec == st->next.tv_sec && now.tv_nsec < st->next.tv_nsec)) return 0;
  now.tv_nsec += 50000000;
  if (now.tv_nsec >= 1000000000) { now.tv_nsec -= 1000000000; now.tv_sec++; }
  st->next = now;

  PyEval_RestoreThread(st->tstate);
  st->interrupted = PyErr_CheckSignals() != 0;
  st->tstate = PyEval_SaveThread();
  return st->interrupted;
}

static void hook_check_interrupt (void) {
  if (look_for_signals()) mi_interrupt();
}

static int hook_interrupted (void) {
  return look_for_signals();
}

// malloc()ed; NULL for NULL, and without memory.
static char *copy_of (const char *s) {
  size_t len = s ? strlen(s) + 1 : 0;
  char  *out = s ? (char *) malloc(len) : NULL;
  if (out) memcpy(out, s, len);
  return out;
}

// Warnings and messages are kept until the call returns: warnings.warn() and
// a handler of logging's can raise, which must not happen under the core's
// feet. Without memory for one, it is lost.
static said_t *keep (int message, const char *text, const char *cls, const char *const *samples, size_t n) {
  call_state_t *st = current;
  if (!st) return NULL;
  said_t *more = (said_t *) realloc(st->said, (st->n_said + 1) * sizeof(said_t));
  if (!more) return NULL;
  st->said  = more;
  said_t *s = &more[st->n_said];
  s->message   = message;
  s->text      = copy_of(text);
  s->cls       = copy_of(cls);
  s->samples   = n ? (char **) malloc(n * sizeof(char *)) : NULL;
  s->n_samples = s->samples ? n : 0;
  for (size_t k = 0; k < s->n_samples; k++) s->samples[k] = copy_of(samples[k]);
  s->pool      = NULL;
  s->fields    = NULL;
  st->n_said++;
  return s;
}

static void hook_warning (const char *msg) {
  size_t             n;
  const char *const *samples = mi_warning_samples(&n);
  said_t               *s = keep(0, msg, mi_warning_class(), samples, n);
  const mi_condition_t *c = mi_condition();
  if (s && c && (s->pool = mi_pool_new()) != NULL) s->fields = mi_condition_fields(s->pool, c);
}

static void hook_message (const mi_message_t *m) {
  (void) keep(1, m->text, m->cls, NULL, 0);
}

static void free_said (call_state_t *st) {
  for (size_t k = 0; k < st->n_said; k++) {
    said_t *s = &st->said[k];
    for (size_t i = 0; i < s->n_samples; i++) free(s->samples[i]);
    free(s->samples);
    mi_pool_free(s->pool);
    free(s->cls);
    free(s->text);
  }
  free(st->said);
}

// To sys.stdout, which a notebook shows (C's stdout it doesn't).
static void hook_print (const char *msg) {
  call_state_t *st = current;
  if (!st) return;
  PyEval_RestoreThread(st->tstate);
  if (!st->interrupted) PySys_FormatStdout("%s", msg);
  st->tstate = PyEval_SaveThread();
}


//======================================================
// The widths of text in a figure, when its `device` asks
// for them: measure(strings, size, font), which gives a
// list of inches (_plot.py).
//======================================================
static PyObject *measure = NULL;

static int widths_of (PyObject *said, int n, double *out) {
  if (!said) return 0;
  for (int k = 0; k < n; k++) {
    PyObject *v = PySequence_GetItem(said, k);
    out[k] = v ? PyFloat_AsDouble(v) : 0;
    Py_XDECREF(v);
    if (PyErr_Occurred()) return 0;
  }
  return 1;
}

static void hook_widths (const char *const *s, int n, double size, int font, double *out) {
  call_state_t *st = current;
  PyEval_RestoreThread(st->tstate);
  PyObject *text = PyList_New(n), *said = NULL;
  for (int k = 0; text && k < n; k++) {
    PyObject *t = PyUnicode_DecodeUTF8(s[k], (Py_ssize_t) strlen(s[k]), "replace");
    if (!t || PyList_SetItem(text, k, t) != 0) { Py_DECREF(text); text = NULL; }
  }
  if (text) said = PyObject_CallFunction(measure, "Odi", text, size, font);
  // (An exception waits, as a signal's does, for the call to end.)
  if (!widths_of(said, n, out)) st->interrupted = 1;
  Py_XDECREF(said);
  Py_XDECREF(text);
  st->tstate = PyEval_SaveThread();
  if (st->interrupted) mi_interrupt();
}

static void hook_open (double size[4], int page) {
  (void) size;   // (As the call's `device` has it.)
  (void) page;
}

static PyObject *core_set_measure (PyObject *self, PyObject *fn) {
  Py_INCREF(fn);
  Py_XDECREF(measure);
  measure = fn;
  const mi_plot_hooks_t hooks = { hook_open, hook_widths };
  mi_set_plot_hooks(&hooks);
  Py_RETURN_NONE;
}


//======================================================
// Python to nodes.
//======================================================
// What the capsule of a dataset is called.
#define DATASET "mieco.dataset"

static mi_node *no_memory (void) {
  PyErr_NoMemory();
  return NULL;
}

// A string, copied into the pool. (PyUnicode_AsUTF8AndSize() is not in
// 3.9's stable ABI.)
static const char *string_in (mi_pool *pool, PyObject *str) {
  PyObject *utf8 = PyUnicode_AsUTF8String(str);
  if (!utf8) return NULL;
  char       *s;
  const char *out = NULL;
  if (PyBytes_AsStringAndSize(utf8, &s, NULL) == 0) {   // Refuses a NUL inside.
    out = mi_pool_string(pool, s);
    if (!out) PyErr_NoMemory();
  }
  Py_DECREF(utf8);
  return out;
}

// A node over an array's own memory. The memoryview goes to `keep`.
static mi_node *array_in (mi_pool *pool, int type, PyObject *values, PyObject *keep) {
  Py_ssize_t size = type == MI_T_DOUBLE ? sizeof(double) : sizeof(int);

  PyObject *view = PyMemoryView_FromObject(values);
  if (!view) return NULL;
  int bad = PyList_Append(keep, view);
  Py_DECREF(view);   // `keep` has it.
  if (bad) return NULL;

  PyObject *format = PyObject_GetAttrString(view, "format");
  if (!format) return NULL;
  int ok = type == MI_T_DOUBLE
    ? PyUnicode_CompareWithASCIIString(format, "d") == 0
    : PyUnicode_CompareWithASCIIString(format, "i") == 0 ||
      (sizeof(long) == sizeof(int) && PyUnicode_CompareWithASCIIString(format, "l") == 0);
  Py_DECREF(format);
  if (!ok) {
    PyErr_SetString(PyExc_TypeError, "the values of a node must be int32 or float64, by its type");
    return NULL;
  }

  const void *data;
  Py_ssize_t  bytes;
  if (PyObject_AsReadBuffer(view, &data, &bytes) != 0) return NULL;   // Refuses gaps.
  mi_node *node = mi_node_wrap(pool, type, data, (size_t) (bytes / size));
  return node ? node : no_memory();
}

static mi_node *node_in (mi_pool *pool, PyObject *x, PyObject *keep) {

  if (!PyTuple_Check(x) || PyTuple_Size(x) != 3) {
    PyErr_SetString(PyExc_TypeError, "a node must be a tuple of its type, values and attributes");
    return NULL;
  }
  long      type   = PyLong_AsLong(PyTuple_GetItem(x, 0));
  PyObject *values = PyTuple_GetItem(x, 1);
  PyObject *attrs  = PyTuple_GetItem(x, 2);
  if (type == -1 && PyErr_Occurred()) return NULL;

  mi_node *node = NULL;
  switch (type) {

    case MI_T_NULL:
      node = mi_node_null(pool);
      if (!node) return no_memory();
      break;

    case MI_T_LOGICAL:
    case MI_T_INTEGER:
    case MI_T_DOUBLE:
      node = array_in(pool, (int) type, values, keep);
      if (!node) return NULL;
      break;

    case MI_T_STRING:
    case MI_T_FORMULA:
    case MI_T_LANGUAGE:
    case MI_T_LIST: {
      if (!PyList_Check(values)) {
        PyErr_SetString(PyExc_TypeError, "the strings or elements of a node must be a list");
        return NULL;
      }
      Py_ssize_t n = PyList_Size(values);
      node = mi_node_new(pool, (int) type, (size_t) n);
      if (!node) return no_memory();
      for (Py_ssize_t k = 0; k < n; k++) {
        PyObject *v = PyList_GetItem(values, k);
        if (!v) return NULL;
        if (type == MI_T_LIST) {
          if (Py_EnterRecursiveCall(" in a nested list")) return NULL;
          node->v.list[k] = node_in(pool, v, keep);
          Py_LeaveRecursiveCall();
          if (!node->v.list[k]) return NULL;
        } else if (v != Py_None) {
          if (!PyUnicode_Check(v)) {
            PyErr_SetString(PyExc_TypeError, "the values of a string node must be str or None");
            return NULL;
          }
          node->v.s[k] = string_in(pool, v);
          if (!node->v.s[k]) return NULL;
        }
      }
      break;
    }

    case MI_T_DATASET: {
      void *dataset = PyCapsule_GetPointer(values, DATASET);
      if (!dataset || PyList_Append(keep, values) != 0) return NULL;
      node = mi_node_wrap(pool, MI_T_DATASET, dataset, 1);
      if (!node) return no_memory();
      break;
    }

    default:
      PyErr_Format(PyExc_ValueError, "%ld is not the type of a node", type);
      return NULL;
  }

  if (attrs != Py_None) {
    if (!PyDict_Check(attrs)) {
      PyErr_SetString(PyExc_TypeError, "the attributes of a node must be a dict or None");
      return NULL;
    }
    PyObject  *key, *value;
    Py_ssize_t pos = 0;
    while (PyDict_Next(attrs, &pos, &key, &value)) {
      if (!PyUnicode_Check(key)) {
        PyErr_SetString(PyExc_TypeError, "the name of an attribute must be a str");
        return NULL;
      }
      const char *name = string_in(pool, key);
      if (!name) return NULL;
      if (Py_EnterRecursiveCall(" in a node's attributes")) return NULL;
      mi_node *a = node_in(pool, value, keep);
      Py_LeaveRecursiveCall();
      if (!a) return NULL;
      int had = node->n_attr;
      mi_node_set_attr(pool, node, name, a);
      if (node->n_attr != had + 1) return no_memory();
    }
  }
  return node;
}


//======================================================
// Nodes to Python.
//======================================================
static PyObject *string_out (const char *s, const char *errors) {
  if (!s) Py_RETURN_NONE;
  return PyUnicode_DecodeUTF8(s, (Py_ssize_t) strlen(s), errors);
}

static void free_dataset (PyObject *capsule) {
  mieco_dataset_free((mi_dataset_t *) PyCapsule_GetPointer(capsule, DATASET));
}

static PyObject *node_out (const mi_node *node) {

  PyObject *values = NULL, *attrs = NULL;
  switch (node->type) {

    case MI_T_NULL:
      values = Py_None;
      Py_INCREF(values);
      break;

    case MI_T_LOGICAL:
    case MI_T_INTEGER:
    case MI_T_DOUBLE:
      values = PyByteArray_FromStringAndSize(
        node->n ? (const char *) node->v.any : "",
        (Py_ssize_t) (node->n * (node->type == MI_T_DOUBLE ? sizeof(double) : sizeof(int))));
      break;

    case MI_T_STRING:
    case MI_T_FORMULA:
    case MI_T_LANGUAGE:
    case MI_T_LIST:
      values = PyList_New((Py_ssize_t) node->n);
      for (size_t k = 0; values && k < node->n; k++) {
        PyObject *v = NULL;
        if (node->type != MI_T_LIST) v = string_out(node->v.s[k], "strict");
        else if (!Py_EnterRecursiveCall(" in a nested list")) {
          v = node_out(node->v.list[k]);
          Py_LeaveRecursiveCall();
        }
        if (!v || PyList_SetItem(values, (Py_ssize_t) k, v) != 0) { Py_DECREF(values); return NULL; }
      }
      break;

    case MI_T_DATASET:
      values = PyCapsule_New(node->v.any, DATASET, free_dataset);
      if (!values) mieco_dataset_free((mi_dataset_t *) node->v.any);
      break;

    default:
      PyErr_Format(PyExc_SystemError, "mieco's core gave a node of the unknown type %d", node->type);
  }
  if (!values) return NULL;

  if (node->n_attr) {
    attrs = PyDict_New();
    for (int k = 0; attrs && k < node->n_attr; k++) {
      PyObject *key = string_out(node->attr_name[k], "strict"), *v = NULL;
      if (key && !Py_EnterRecursiveCall(" in a node's attributes")) {
        v = node_out(node->attr[k]);
        Py_LeaveRecursiveCall();
      }
      int bad = !v || PyDict_SetItem(attrs, key, v) != 0;
      Py_XDECREF(key);
      Py_XDECREF(v);
      if (bad) { Py_DECREF(attrs); attrs = NULL; }
    }
    if (!attrs) { Py_DECREF(values); return NULL; }
  } else {
    attrs = Py_None;
    Py_INCREF(attrs);
  }
  return Py_BuildValue("(iNN)", node->type, values, attrs);
}


//======================================================
// The call.
//======================================================

// A signal's handler that calls mieco while a call of the same thread runs
// would wait for the core's lock for ever.
static int begin_call (call_state_t *st) {
  if (current) {
    PyErr_SetString(PyExc_RuntimeError, "mieco can't be called while a call of the same thread runs (from a signal's handler).");
    return -1;
  }
  memset(st, 0, sizeof(*st));
  current    = st;
  st->tstate = PyEval_SaveThread();
  return 0;
}

// A list of fields as a node, or None.
static PyObject *fields_out (const mi_node *fields) {
  if (fields) return node_out(fields);
  Py_INCREF(Py_None);
  return Py_None;
}

// A warning or message as (whether a message, text, class, samples or None,
// fields or None).
static PyObject *said_out (const said_t *s) {
  PyObject *samples = NULL;
  if (s->n_samples) {
    samples = PyList_New((Py_ssize_t) s->n_samples);
    for (size_t k = 0; samples && k < s->n_samples; k++) {
      PyObject *v = string_out(s->samples[k], "replace");
      if (!v || PyList_SetItem(samples, (Py_ssize_t) k, v) != 0) { Py_DECREF(samples); samples = NULL; }
    }
    if (!samples) return NULL;
  } else {
    samples = Py_None;
    Py_INCREF(samples);
  }
  return Py_BuildValue("(NNNNN)", PyBool_FromLong(s->message), string_out(s->text ? s->text : "", "replace"),
                       string_out(s->cls, "replace"), samples, fields_out(s->fields));
}

// (status, value, message, arg, sample, said, fields, class), or NULL when a signal's
// handler raised an exception. `value` is taken.
static PyObject *end_call (call_state_t *st, int status, const mi_node *result) {
  PyEval_RestoreThread(st->tstate);
  current = NULL;

  PyObject *said = NULL, *value = NULL;
  if (st->interrupted) {
    // The kernels that free their own memory first report an interrupt as
    // an error, so the status doesn't tell.
    if (!PyErr_Occurred()) PyErr_SetNone(PyExc_KeyboardInterrupt);
  } else {
    said = PyList_New(0);
    for (size_t k = 0; said && k < st->n_said; k++) {
      PyObject *s = said_out(&st->said[k]);
      if (!s || PyList_Append(said, s) != 0) { Py_DECREF(said); said = NULL; }
      Py_XDECREF(s);
    }
    if (said) {
      if (result) value = node_out(result);
      else { value = Py_None; Py_INCREF(value); }
    }
  }
  free_said(st);
  if (!value) { Py_XDECREF(said); return NULL; }

  // (A message cut to fit its buffer may end inside a character.)
  int bad = status != MIECO_OK;
  return Py_BuildValue(
    "(iNNNNNNN)", status, value,
    string_out(bad ? mieco_error()        : NULL, "replace"),
    string_out(bad ? mieco_error_arg()    : NULL, "replace"),
    string_out(bad ? mieco_error_sample() : NULL, "replace"), said,
    fields_out(bad ? mieco_error_fields() : NULL),
    string_out(bad ? mieco_error_class()  : NULL, "replace"));
}

static PyObject *core_call (PyObject *self, PyObject *args) {
  PyObject   *fn, *x, *out = NULL;
  if (!PyArg_ParseTuple(args, "UO", &fn, &x)) return NULL;

  PyObject *keep = PyList_New(0);
  mi_pool  *pool = mi_pool_new();
  if (!pool) PyErr_NoMemory();
  if (keep && pool) {
    const char *name = string_in(pool, fn);
    mi_node    *node = name ? node_in(pool, x, keep) : NULL;
    mi_node    *result = NULL;
    call_state_t st;
    if (node && begin_call(&st) == 0) {
      int status = mieco_call(name, node, pool, &result);
      out = end_call(&st, status, result);
    }
  }
  mi_pool_free(pool);
  Py_XDECREF(keep);
  return out;
}


//======================================================
// For the tests: a guarded call that only asks, for up
// to `seconds`, whether to stop, as a long kernel does:
// with mi_check_interrupt(), or (`own`) as those with
// memory of their own to free.
//======================================================
static PyObject *core_spin (PyObject *self, PyObject *args) {
  double seconds;
  int    own = 0;
  if (!PyArg_ParseTuple(args, "d|i", &seconds, &own)) return NULL;
  call_state_t st;
  if (begin_call(&st) != 0) return NULL;
  if (MI_GUARD()) {
    struct timespec from, now;
    clock_gettime(CLOCK_MONOTONIC, &from);
    do {
      if (!own) mi_check_interrupt();
      else if (mi_interrupted()) mi_error("Interrupted.");
      clock_gettime(CLOCK_MONOTONIC, &now);
    } while ((double) (now.tv_sec - from.tv_sec) + 1e-9 * (double) (now.tv_nsec - from.tv_nsec) < seconds);
    mi_printf("spun for %g seconds\n", seconds);
  }
  return end_call(&st, mi_end(), NULL);
}


//======================================================
// The module.
//======================================================
static PyObject *core_has (PyObject *self, PyObject *fn) {
  PyObject *utf8 = PyUnicode_AsUTF8String(fn);
  if (!utf8) return NULL;
  int has = mieco_has(PyBytes_AsString(utf8));
  Py_DECREF(utf8);
  return PyBool_FromLong(has);
}

static PyObject *core_functions (PyObject *self, PyObject *noargs) {
  int       n   = mieco_n_functions();
  PyObject *out = PyList_New(n);
  for (int i = 0; out && i < n; i++) {
    PyObject *s = PyUnicode_FromString(mieco_function(i));
    if (!s || PyList_SetItem(out, i, s) != 0) { Py_DECREF(out); return NULL; }
  }
  return out;
}

static PyObject *core_version (PyObject *self, PyObject *noargs) {
  return PyUnicode_FromString(mieco_version());
}

static PyObject *core_has_threads (PyObject *self, PyObject *noargs) {
  return PyBool_FromLong(mi_has_threads());
}

static PyMethodDef methods[] = {
  { "call",        core_call,        METH_VARARGS, "call(fn, args): (status, value, message, arg, sample, warnings and messages, fields, class)" },
  { "spin",        core_spin,        METH_VARARGS, "spin(seconds, own=0): for the tests of interrupts" },
  { "has",         core_has,         METH_O,       "has(fn): whether the core has the function" },
  { "functions",   core_functions,   METH_NOARGS,  "functions(): the names of the core's functions" },
  { "version",     core_version,     METH_NOARGS,  "version(): mieco's version, as DESCRIPTION has it" },
  { "set_measure", core_set_measure, METH_O,       "set_measure(fn): the widths of text on a device, fn(strings, size, font)" },
  { "has_threads", core_has_threads, METH_NOARGS,  "has_threads(): whether the core runs on several threads" },
  { NULL, NULL, 0, NULL }
};

static struct PyModuleDef module = {
  PyModuleDef_HEAD_INIT, "mieco._core", "mieco's core library.", -1, methods, NULL, NULL, NULL, NULL
};

PyMODINIT_FUNC PyInit__core (void) {
  // What isn't set here stays the core's own: memory, errors, their guard.
  static const mi_hooks_t hooks = {
    .warning         = hook_warning,
    .message         = hook_message,
    .check_interrupt = hook_check_interrupt,
    .interrupted     = hook_interrupted,
    .print           = hook_print
  };
  mi_set_hooks(&hooks);
  init_cpu_info();
  return PyModule_Create(&module);
}
