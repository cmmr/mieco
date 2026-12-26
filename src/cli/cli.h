// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The command-line program in C: mieco's core without R (plans/cli.md is
// its contract, plans/cli_native.md how it is built). It is a port of
// mieco's own R program (R/cli.r, R/cli_run.r, R/cli_files.r, R/cli_help.r):
// a function here names the one that it is.
//
// A command is one guarded call of the core (MI_GUARD()): its memory is
// mi_alloc()'s, and its errors are mi_input_error() (status 2), mi_error()
// (1) and mi_not_native() (3), which main.c reports.

#ifndef MIECO_CLI_H
#define MIECO_CLI_H

#include "mieco_core.h"
#include "mieco_api.h"
#include "frame.h"        // mi_text()
#include "gzip.h"
#include "moxi_write.h"
#include "json.h"
#include "result_file.h"
#include "text_out.h"
#include "text_table.h"
#include "schema.h"

#include <stdio.h>

// What to run for what this program lacks.
#define USE_R "use mieco's R package, whose program runs it (`system.file(\"exec\", \"mieco\", package = \"mieco\")`)"


//======================================================
// The command that runs (main.c).
//======================================================
typedef struct {
  int             json;       // --messages json
  const cli_fn_t *fn;         // Its arguments are flags in messages.
  int             own_error;  // The mi_error() to come is the program's.
  int             checking;   // `mieco check`: an input error is a problem.
  char           *unfinished; // A file being written (malloc()ed), or NULL.
} cli_state_t;

extern cli_state_t cli;

int  cli_main(int argc, char **argv);   // One command; the exit status.

// An error of the program's own that is not in what it was given (status 1).
MI_NORET void cli_fail(const char *fmt, ...) MI_PRINTF(1, 2);

// Something to know, on the standard error: "note" or "warning".
void cli_say(const char *level, const char *text);


//======================================================
// Text (main.c).
//======================================================
int    cli_same(const char *a, const char *b);   // Whatever the case of a letter.
int    cli_is_number(const char *s);             // CLI_NUMBER
double cli_number(const char *s);
const char *cli_listed(const char *words);       // "a b" as "a, b"

// Up to three of `words` that are near `word`, as ". Did you mean a, b?", each
// after `before`; else `other`.
const char *cli_near(const char *word, const char *const *words, int n, int most, const char *before, const char *other);


//======================================================
// Files (files.c, md5.c). Names are UTF-8.
//======================================================
int  cli_exists(const char *path);      // A file, not a folder.
FILE *cli_open(const char *path, const char *mode);
void  cli_remove(const char *path);      // Also when no command runs.

// The bytes of a file and a further NUL; md5 (33 characters) is of them. Those
// of a gzipped file are what is in it, but for md5.
char *cli_read_file(const char *path, size_t *n, char *md5, const mi_source_t *src);

// What a file is, from how it starts: cli_sniff().
enum { FILE_TABLE, FILE_JSON, FILE_NEWICK, FILE_MOXI, FILE_BIOM };
int cli_kind_of_file(const char *bytes, size_t n);

// An error unless `path` ("-": the standard output) can be written.
void cli_can_write(const char *path);

// Writes a file: opened under another name, and renamed when it is closed.
// With a name ending in .gz, gzipped.
typedef struct cli_file cli_file_t;
cli_file_t *cli_create(const char *path);
mi_out_t    cli_out(cli_file_t *f);
void        cli_close(cli_file_t *f);

void  cli_md5(const char *s, size_t n, char hex[33]);


//======================================================
// The words of a command (args.c).
//======================================================
typedef struct {
  const char  *name;
  const char **values;
  int          n;
} cli_flag_t;

typedef struct { const char *name, *file; } cli_part_t;

typedef struct {
  const cli_fn_t *fn;
  mi_json_t      *record;             // The call record (plans/cli.md).
  const char     *out, *result, *call;
  cli_part_t     *parts;              // --part
  int             n_parts;
  int             cpus;               // 0: not given
} cli_job_t;

const cli_fn_t *cli_function(const char *word);
int  cli_flags(char *const *words, int n, cli_flag_t **out);
void cli_job(const cli_fn_t *fn, const cli_flag_t *flags, int n, const mi_json_t *record, cli_job_t *job);

// "rows" or "columns", where a table of text has its samples; and the error
// for `margin`, which R's functions have for that.
int  cli_is_side(const char *s);
MI_NORET void cli_no_margin(const char *where);

// A call record in a file, checked.
mi_json_t *cli_call_read(const char *path);
mi_json_t *cli_call_check(const mi_json_t *doc);


//======================================================
// Running (run.c), and the help (help.c).
//======================================================
int  cli_run(cli_job_t *job);
int  cli_check(cli_job_t *job);
int  cli_convert(char *const *words, int n);
void cli_check_out(const cli_problems_t *problems, const mi_json_t *record);
void cli_schema(char *const *words, int n);
void cli_help(void);
void cli_help_convert(void);
void cli_help_function(const cli_fn_t *fn);

#endif
