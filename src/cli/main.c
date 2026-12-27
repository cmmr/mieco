// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The command-line program: a command, its errors and its exit status
// (mieco_cli(), cli_main() and cli_say(), R/cli.r).

#include "cli.h"
#include "call.h"   // mi_call_reset()
#include "cpus.h"

#if defined(_WIN32)
#  include <windows.h>
#  include <fcntl.h>
#  include <io.h>
#endif

cli_state_t cli;


//======================================================
// Text.
//======================================================
int cli_same (const char *a, const char *b) {
  for (;; a++, b++) {
    char x = *a >= 'A' && *a <= 'Z' ? (char) (*a + 32) : *a, y = *b >= 'A' && *b <= 'Z' ? (char) (*b + 32) : *b;
    if (x != y) return 0;
    if (!x)     return 1;
  }
}

const char *cli_flag_name (const char *arg) {
  return mi_text("--%s%s", cli.prefix ? cli.prefix : "", arg);
}

int cli_is_number (const char *s) {
  return mi_is_number_text(s);
}

double cli_number (const char *s) {
  return mi_number_of_text(s);
}

const char *cli_listed (const char *words) {
  char *out = (char *) mi_alloc(2 * strlen(words) + 1, 1), *at = out;
  for (const char *w = words; *w; w++) { if (*w == ' ') *at++ = ','; *at++ = *w; }
  *at = '\0';
  return out;
}

// How many letters to change, add or take out to make `b` of `a` (adist()).
static int distance (const char *a, const char *b) {
  size_t n = strlen(a), m = strlen(b);
  int   *d = (int *) mi_alloc(m + 1, sizeof(int));
  for (size_t j = 0; j <= m; j++) d[j] = (int) j;
  for (size_t i = 1; i <= n; i++) {
    int corner = d[0];
    d[0] = (int) i;
    for (size_t j = 1; j <= m; j++) {
      int best = corner + (a[i - 1] != b[j - 1]);
      corner = d[j];
      if (d[j] + 1 < best)     best = d[j] + 1;
      if (d[j - 1] + 1 < best) best = d[j - 1] + 1;
      d[j] = best;
    }
  }
  return d[m];
}

const char *cli_near (const char *word, const char *const *words, int n, int most, const char *before, const char *other) {
  size_t len = strlen(word), reach = len / 4 > 1 ? len / 4 : 1;
  int    hits = 0;
  const char *all = "";
  // (Nothing is near a word that is longer than all of them by far.)
  for (int k = 0; k < n && hits < most && len < 200; k++)
    if ((size_t) distance(word, words[k]) <= reach) all = mi_text("%s%s%s%s", all, hits++ ? ", " : "", before, words[k]);
  return hits ? mi_text(". Did you mean %s?", all) : other;
}


//======================================================
// What the program says: cli_say(). No memory of a call,
// as an error is said after it.
//======================================================
static void put_err (void *ctx, const char *s, size_t n) { (void) ctx; fwrite(s, 1, n, stderr); }
static const mi_out_t ERR = { put_err, NULL };

// The message with the function's arguments as flags, `name` as --name, and
// without what is no text (a long message may have been cut inside a letter).
static char *message_text (const char *s) {
  while (*s == ' ' || *s == '\t' || *s == '\n' || *s == '\r') s++;
  size_t n   = strlen(s), m = 0;
  // (An argument of a figure is longer by its prefix than its two backticks.)
  char  *out = (char *) malloc(4 * n + 1);
  if (!out) return NULL;
  while (n && strchr(" \t\n\r", s[n - 1])) n--;
  for (size_t k = 0; k < n; ) {
    if (s[k] == '`') {
      size_t len = strcspn(s + k + 1, "`");
      int    hit = 0;
      for (int p = 0; p < cli.specs.n && !hit; p++) {
        const char *name = cli.specs.param[p]->name;
        hit = strlen(name) == len && k + 1 + len < n && memcmp(name, s + k + 1, len) == 0;
      }
      if (hit) {
        out[m++] = '-';
        out[m++] = '-';
        for (const char *c = cli.prefix ? cli.prefix : ""; *c; c++) out[m++] = *c;
        memcpy(out + m, s + k + 1, len);
        m += len;
        k += len + 2;
        continue;
      }
    }
    size_t w = 1;
    if ((unsigned char) s[k] >= 0x80) {
      while (w < 4 && k + w < n && ((unsigned char) s[k + w] & 0xC0) == 0x80) w++;
      if (!mi_utf8_valid(s + k, w)) { out[m++] = '?'; k++; continue; }
    }
    memcpy(out + m, s + k, w);
    m += w;
    k += w;
  }
  out[m] = '\0';
  return out;
}

// ,"name":["...", ...]: text, or numbers as text (the positions of samples
// without names).
static void say_all (const char *name, const mi_node *x) {
  if (!x || !x->n || (x->type != MI_T_STRING && x->type != MI_T_INTEGER)) return;
  fprintf(stderr, ",\"%s\":[", name);
  for (size_t k = 0; k < x->n; k++) {
    if (k) fputc(',', stderr);
    if (x->type == MI_T_STRING) mi_out_json_string(&ERR, x->v.s[k]); else fprintf(stderr, "\"%d\"", x->v.i[k]);
  }
  fputc(']', stderr);
}

// `cls`: the condition's class in R, and `more`, the others that it has, words
// with a space between.
static void say (const char *level, const char *cls, const char *more, const char *message, const char *arg, const mi_node *samples, const mi_node *columns) {

  char *text = message_text(message);
  if (!text) return; // # nocov

  if (!cli.json) {
    fprintf(stderr, "mieco: %s: ", level);
    for (const char *s = text; *s; s++) { fputc(*s, stderr); if (*s == '\n') fputs("  ", stderr); }
    fputc('\n', stderr);
  }
  else {
    fprintf(stderr, "{\"level\":\"%s\",\"class\":[", level);
    if (cls) { mi_out_json_string(&ERR, cls); fputc(',', stderr); }
    fputc('"', stderr);
    for (const char *s = more; *s; s++) if (*s == ' ') fputs("\",\"", stderr); else fputc(*s, stderr);
    fputs("\"],\"message\":", stderr);
    mi_out_json_string(&ERR, text);
    if (arg) { fputs(",\"arg\":", stderr); mi_out_json_string(&ERR, arg); }
    if (cli.code[0] && strcmp(level, "error") == 0) fprintf(stderr, ",\"code\":\"%s\"%s", cli.code, cli.more ? cli.more : "");   // (cli_refuse())
    say_all("samples", samples);
    say_all("columns", columns);
    fputs("}\n", stderr);
  }
  free(text);
}

void cli_say (const char *level, const char *text) {
  int note = strcmp(level, "note") == 0;
  say(level, NULL, note ? "simpleCondition condition" : "simpleWarning warning condition", text, NULL, NULL, NULL);
}

static void on_message (const mi_message_t *m) {
  say("note", m->cls ? m->cls : "simpleMessage", "message condition", m->text, m->arg, NULL, m->value ? mi_node_attr(m->value, ".columns") : NULL);
}

static void on_warning (const char *msg) {
  size_t                n;
  const char           *cls     = mi_warning_class();
  const char *const    *names   = mi_warning_samples(&n);
  const mi_condition_t *c       = mi_condition();
  const mi_node        *samples = c ? c->samples : names ? mi_node_wrap(NULL, MI_T_STRING, names, n) : NULL;
  say("warning", cls, cls ? "mieco_warning warning condition" : "simpleWarning warning condition", msg, NULL, samples, c ? c->columns : NULL);
}

MI_NORET void cli_fail (const char *fmt, ...) {
  char    msg[1024];
  va_list ap;
  va_start(ap, fmt);
  mi_vsnprintf(msg, sizeof msg, fmt, ap);
  va_end(ap);
  cli.own_error = 1;
  mi_error("%s", msg);
}


//======================================================
// The command: cli_main().
//======================================================
static int ends_with (const char *s, const char *end) {
  size_t n = strlen(s), m = strlen(end);
  return n >= m && strcmp(s + n - m, end) == 0;
}

static int run_words (int n, char *const *words) {

  for (int k = 0; k < n; k++) if (!mi_utf8_valid(words[k], strlen(words[k]))) mi_input_error(NULL, NULL, "The words of the command are not in UTF-8.");

  // `mieco help bray` is `mieco bray --help`.
  int help = 0;
  while (n > 1 && strcmp(words[0], "help") == 0) { words++; n--; help = 1; }
  if (!n || (strcmp(words[0], "--help") == 0 || strcmp(words[0], "-h") == 0 || strcmp(words[0], "help") == 0)) {
    cli_help();
    return n ? 0 : 2;
  }
  const char *word = words[0];
  words++;
  n--;
  if (strcmp(word, "--version") == 0) {
    cli_file_t *f   = cli_create("-");
    mi_out_t    out = cli_out(f);
    mi_out(&out, mi_text("mieco %s\n", mieco_version()));
    cli_close(f);
    return 0;
  }
  if (strcmp(word, "schema") == 0) { cli_schema(words, n); return 0; }
  if (strcmp(word, "convert") == 0) return cli_convert(words, n);
  if (*word == '-') mi_input_error(NULL, NULL, "The first word must be a function or a command, not \"%s\": see `mieco --help`.", word);

  int              check = strcmp(word, "check") == 0;
  const mi_json_t *record = NULL;
  if (check || strcmp(word, "run") == 0) {
    if (!n || *words[0] == '-') mi_input_error(NULL, NULL, "`mieco %s` needs %sthe file of a call.", word, check ? "a function, or " : "");
    word = words[0];
    words++;
    n--;
    int known = 0;
    for (const cli_fn_t    *f = CLI_FNS;    f->name; f++) known |= strcmp(f->name, word) == 0;
    for (const cli_other_t *o = CLI_OTHERS; o->name; o++) known |= strcmp(o->name, word) == 0;
    if (!check || ends_with(word, ".json") || ends_with(word, ".json.gz") || (!known && cli_exists(word))) record = cli_call_read(word);
  }
  const cli_fn_t *fn = cli_function(record ? mi_json_get(record, "fn")->v.s : word);

  cli_flag_t *flags;
  int         n_flags = cli_flags(words, n, &flags);
  for (int k = 0; k < n_flags; k++) help |= strcmp(flags[k].name, "help") == 0;
  if (help) {
    const char *chosen = "";
    for (int k = 0; k < n_flags && fn->selector; k++) if (strcmp(flags[k].name, fn->selector) == 0 && flags[k].n && !*chosen) chosen = flags[k].values[0];
    cli_help_function(cli_specs(fn, chosen), *chosen != '\0');
    return 0;
  }

  cli_job_t job;
  cli_job(fn, NULL, flags, n_flags, record, &job);
  return check ? cli_check(&job) : cli_run(&job);
}

// The one problem of a call that is checked, on the standard output: an input error on
// the way to the check (`fields`: its samples and columns).
static int check_problem (const char *arg, const char *text, const mi_node *fields) {
  if (MI_GUARD()) {
    mi_finding_t  p   = { arg, text, "invalid", "input", mi_node_get(fields, "samples"), mi_node_get(fields, "columns"), NULL, NULL };
    mi_findings_t all = { &p, 1, 1 };
    cli_check_out(&all, NULL);
  }
  return mi_end();
}

int cli_main (int argc, char **argv) {

  memset(&cli, 0, sizeof cli);
  init_cpu_info();   // (Without it the core takes the process for a fork, and uses one thread.)
  for (int k = 1; k < argc; k++)
    if (strcmp(argv[k], "--messages=json") == 0 || (strcmp(argv[k], "--messages") == 0 && k + 1 < argc && strcmp(argv[k + 1], "json") == 0)) cli.json = 1;

  mi_hooks_t hooks;
  memset(&hooks, 0, sizeof hooks);   // (The others stay the core's own.)
  hooks.warning = on_warning;
  hooks.message = on_message;
  mi_set_hooks(&hooks);

  volatile int status = 1;
  if (MI_GUARD()) {
    mi_call_reset();
    status = run_words(argc - 1, argv + 1);
  }
  mi_call_reset();
  int over = mi_end();

  if (cli.unfinished) {
    cli_remove(cli.unfinished);
    free(cli.unfinished);
    cli.unfinished = NULL;
  }
  if (over == MI_OK) return status;

  // What went wrong, as text of this function's own: the next call has its own
  // errors.
  char *text = message_text(mi_last_error()), *arg = NULL;
  if (mi_last_error_arg()) arg = message_text(mi_last_error_arg());
  if (over == MI_INPUT_ERROR && cli.checking && text) {
    if (check_problem(arg, text, mieco_error_fields()) != MI_OK) over = MI_ERROR;
  }
  else {
    // (Its samples and columns are copies that outlive the call.)
    const char    *sample = mi_last_error_sample();
    const mi_node *fields = over == MI_INPUT_ERROR ? mieco_error_fields() : NULL;
    mi_node        one    = { MI_T_STRING, 1, { NULL }, 0, NULL, NULL };
    one.v.s = &sample;
    const char *more =
        over == MI_INPUT_ERROR ? "mieco_input_error mieco_error error condition"
      : over == MI_NOT_NATIVE  ? "mieco_cli_unsupported mieco_error error condition"
      : cli.own_error          ? "mieco_error error condition"
      :                          "simpleError error condition";
    say("error", over == MI_INPUT_ERROR ? mieco_error_class() : NULL, more, text ? text : "", arg,
        fields ? mi_node_get(fields, "samples") : sample ? &one : NULL, mi_node_get(fields, "columns"));
  }
  free(text);
  free(arg);
  free(cli.more);
  cli.more = NULL;
  return over == MI_INPUT_ERROR ? 2 : over == MI_NOT_NATIVE ? 3 : 1;
}


//======================================================
// The system's entry. On Windows the words come as wide
// text, whatever the code page, and without the runtime
// taking `*` for a list of files.
//======================================================
#if defined(_WIN32)

int _dowildcard = 0;

int wmain (int argc, wchar_t **wide) {
  _setmode(_fileno(stdout), _O_BINARY);
  _setmode(_fileno(stderr), _O_BINARY);
  char **argv = (char **) calloc((size_t) argc + 1, sizeof(char *));
  if (!argv) return 1;
  for (int k = 0; k < argc; k++) {
    int n = WideCharToMultiByte(CP_UTF8, 0, wide[k], -1, NULL, 0, NULL, NULL);
    argv[k] = (char *) calloc((size_t) n + 1, 1);
    if (!argv[k]) return 1;
    WideCharToMultiByte(CP_UTF8, 0, wide[k], -1, argv[k], n, NULL, NULL);
  }
  int status = cli_main(argc, argv);
  stop_thread_pool();
  for (int k = 0; k < argc; k++) free(argv[k]);
  free(argv);
  return status;
}

#else

int main (int argc, char **argv) {
  int status = cli_main(argc, argv);
  stop_thread_pool();
  return status;
}

#endif
