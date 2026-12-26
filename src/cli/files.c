// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Files (cli.h): read whole, written complete or not at all. Names are
// UTF-8 on every system.

#if !defined(_WIN32)
#  define _XOPEN_SOURCE 700   // realpath()
#endif

#include "cli.h"

#include <errno.h>
#include <fcntl.h>
#include <sys/stat.h>
#if defined(_WIN32)
#  include <windows.h>
#  include <io.h>
#  include <process.h>
#else
#  include <unistd.h>
#endif


//======================================================
// The system's.
//======================================================
#if defined(_WIN32)

static wchar_t *wide (const char *s) {
  int      n = MultiByteToWideChar(CP_UTF8, 0, s, -1, NULL, 0);
  wchar_t *w = (wchar_t *) mi_alloc((size_t) n + 1, sizeof(wchar_t));
  MultiByteToWideChar(CP_UTF8, 0, s, -1, w, n);
  w[n] = 0;
  return w;
}

FILE *cli_open (const char *path, const char *mode) { return _wfopen(wide(path), wide(mode)); }

static int is_folder (const char *path) {
  DWORD a = GetFileAttributesW(wide(path));
  return a != INVALID_FILE_ATTRIBUTES && (a & FILE_ATTRIBUTE_DIRECTORY);
}
static int is_there (const char *path) { return GetFileAttributesW(wide(path)) != INVALID_FILE_ATTRIBUTES; }

// (What a folder's permissions say on Windows is only known by trying.)
static int can_write_in (const char *folder) { return is_folder(folder); }

// A new file for writing, or NULL (errno EEXIST: the name is taken).
static FILE *create_new (const char *path) {
  int fd = _wopen(wide(path), _O_CREAT | _O_EXCL | _O_WRONLY | _O_BINARY, _S_IREAD | _S_IWRITE);
  return fd < 0 ? NULL : _fdopen(fd, "wb");
}
static int move_over (const char *from, const char *to) {
  return MoveFileExW(wide(from), wide(to), MOVEFILE_REPLACE_EXISTING | MOVEFILE_WRITE_THROUGH) != 0;
}
void cli_remove (const char *path) {
  // (Outside a command, so without its memory.)
  wchar_t w[4096];
  if (MultiByteToWideChar(CP_UTF8, 0, path, -1, w, 4096)) _wremove(w);
}
static long process_id (void) { return (long) _getpid(); }
static int  is_separator (char c) { return c == '/' || c == '\\' || c == ':'; }
static const char *true_name (const char *path) { return path; }
static int  is_device (const char *path) { return cli_same(path, "NUL"); }

#else

FILE *cli_open (const char *path, const char *mode) { return fopen(path, mode); }

static int is_folder (const char *path) {
  struct stat s;
  return stat(path, &s) == 0 && S_ISDIR(s.st_mode);
}
static int is_there (const char *path) { struct stat s; return stat(path, &s) == 0; }
static int can_write_in (const char *folder) { return is_folder(folder) && access(folder, W_OK) == 0; }
static FILE *create_new (const char *path) {
  int fd = open(path, O_CREAT | O_EXCL | O_WRONLY, 0666);
  return fd < 0 ? NULL : fdopen(fd, "wb");
}
static int  move_over (const char *from, const char *to) { return rename(from, to) == 0; }
void cli_remove (const char *path) { unlink(path); }
static long process_id (void) { return (long) getpid(); }
static int  is_separator (char c) { return c == '/'; }

// What a link points to is replaced, not the link.
static const char *true_name (const char *path) {
  char       *real = realpath(path, NULL);
  const char *out  = real ? mi_text("%s", real) : path;
  free(real);
  return out;
}
static int is_device (const char *path) {
  return strncmp(path, "/dev/", 5) == 0 || strncmp(path, "/proc/", 6) == 0;
}

#endif

int cli_exists (const char *path) {
  return is_there(path) && !is_folder(path);
}

static const char *folder_of (const char *path) {
  size_t n = strlen(path);
  while (n && !is_separator(path[n - 1])) n--;
  if (!n) return ".";
  // (Without the separator, but for a root's.)
  size_t m = n;
  while (m > 1 && (path[m - 1] == '/' || path[m - 1] == '\\') && path[m - 2] != ':') m--;
  return mi_text("%.*s", (int) m, path);
}

static const char *name_of (const char *path) {
  size_t n = strlen(path);
  while (n && !is_separator(path[n - 1])) n--;
  return path + n;
}


//======================================================
// Reading.
//======================================================
char *cli_read_file (const char *path, size_t *n, char *md5, const mi_source_t *src) {

  if (!cli_exists(path))
    mi_input_error(src->arg, NULL, "%s: there is no file \"%s\".", src->label, path);
  FILE *f = cli_open(path, "rb");
  if (!f) mi_input_error(src->arg, NULL, "%s: the file \"%s\" can't be read.", src->label, path);

  // Its size, where it has one (a pipe hasn't), and a little more.
  size_t cap = 65536, len = 0;
  if (fseek(f, 0, SEEK_END) == 0) {
    long size = ftell(f);
    if (size > 0) cap = (size_t) size + 2;
    rewind(f);
  }
  clearerr(f);
  char *s = (char *) malloc(cap);
  while (s) {
    len += fread(s + len, 1, cap - 1 - len, f);
    if (len < cap - 1) break;
    char *more = cap > SIZE_MAX / 2 ? NULL : (char *) realloc(s, 2 * cap);
    if (!more) free(s);
    s    = more;
    cap *= 2;
  }
  int failed = ferror(f);
  fclose(f);
  if (!s) mi_error("cannot allocate %g bytes", (double) cap); // # nocov

  // (The call's own memory from here on, so that an error frees it.)
  char *out = NULL;
  if (!failed) {
    out = (char *) mi_alloc(len + 1, 1);
    memcpy(out, s, len);
    out[len] = '\0';
  }
  free(s);
  if (failed) mi_input_error(src->arg, NULL, "%s: the file \"%s\" can't be read.", src->label, path);

  if (md5) cli_md5(out, len, md5);
  *n = len;
  if (len >= 2 && memcmp(out, "\x1f\x8b", 2) == 0) {
    out = mi_gunzip(out, len, n);
    if (!out) mi_input_error(src->arg, NULL, "%s: the file \"%s\" is gzipped, and damaged or not complete.", src->label, path);
  }
  else if (len >= 6 && (memcmp(out, "BZh", 3) == 0 || memcmp(out, "\xFD" "7zXZ\0", 6) == 0))
    mi_input_error(src->arg, NULL, "%s: the file \"%s\" is compressed by another program than gzip.", src->label, path);
  return out;
}

int cli_kind_of_file (const char *s, size_t n) {
  if (n >= 9 && memcmp(s, "\x89MOXI\r\n\x1A\n", 9) == 0) return FILE_MOXI;
  // (A result file: JSON whose first member says so. Other JSON is a BIOM table.)
  int form = mi_biom_form(s, n);
  if (n > 512) n = 512;
  size_t k = n >= 3 && memcmp(s, "\xEF\xBB\xBF", 3) == 0 ? 3 : 0;
  while (k < n && (s[k] == ' ' || s[k] == '\t' || s[k] == '\r' || s[k] == '\n')) k++;
  if (form == MI_BIOM_JSON) {
    for (k++; k < n && (s[k] == ' ' || s[k] == '\t' || s[k] == '\r' || s[k] == '\n'); k++) {}
    return n - k >= 14 && memcmp(s + k, "\"mieco_result\"", 14) == 0 ? FILE_JSON : FILE_BIOM;
  }
  if (form) return FILE_BIOM;
  if (k < n && (s[k] == '(' || s[k] == '[')) return FILE_NEWICK;
  return FILE_TABLE;
}


//======================================================
// Writing: cli_write(), cli_put(), cli_can_write().
//======================================================
void cli_can_write (const char *path) {
  if (strcmp(path, "-") == 0) return;
  if (is_folder(path) || !*name_of(path)) mi_input_error(NULL, NULL, "\"%s\" is a folder, not a file to write.", path);
  if (!can_write_in(folder_of(path)))
    mi_input_error(NULL, NULL, "There is no folder \"%s\" that \"%s\" can be written in.", folder_of(path), name_of(path));
}

struct cli_file {
  FILE       *f;
  const char *path;   // As given, for messages.
  const char *to;     // What the finished file is renamed to; NULL: nothing is.
  mi_gz_t   *gz;
};

MI_NORET static void not_written (const char *path) {
  cli_fail(strcmp(path, "-") == 0 ? "The standard output can't be written." : "\"%s\" can't be written.", path);
}

static void put_plain (void *ctx, const char *s, size_t n) {
  cli_file_t *f = (cli_file_t *) ctx;
  if (n && fwrite(s, 1, n, f->f) != n) {
    if (f->to) { fclose(f->f); f->f = NULL; }   // (Closed, so that it can be removed.)
    not_written(f->path);
  }
}

static void put_gz (void *ctx, const char *s, size_t n) {
  mi_gz_put(((cli_file_t *) ctx)->gz, s, n);
}

cli_file_t *cli_create (const char *path) {

  cli_file_t *f = (cli_file_t *) mi_alloc(1, sizeof(cli_file_t));
  memset(f, 0, sizeof(*f));
  f->path = path;
  if (strcmp(path, "-") == 0) { f->f = stdout; return f; }

  cli_can_write(path);
  if (is_device(path)) f->f = cli_open(path, "wb");
  else {
    f->to = is_there(path) ? true_name(path) : path;
    for (int k = 0; k < 100 && !f->f; k++) {
      const char *tmp = mi_text("%s/.mieco-%ld-%d", folder_of(f->to), process_id(), k);
      errno = 0;
      f->f  = create_new(tmp);
      if (!f->f) { if (errno == EEXIST) continue; break; }
      cli.unfinished = (char *) malloc(strlen(tmp) + 1);
      if (cli.unfinished) strcpy(cli.unfinished, tmp);
    }
  }
  if (!f->f) not_written(path);

  size_t n = strlen(path);
  if (n >= 3 && strcmp(path + n - 3, ".gz") == 0) {
    mi_out_t to = { put_plain, f };
    f->gz = mi_gz_new(&to);
  }
  return f;
}

mi_out_t cli_out (cli_file_t *f) {
  mi_out_t out = { f->gz ? put_gz : put_plain, f };
  return out;
}

void cli_close (cli_file_t *f) {
  if (f->gz) mi_gz_end(f->gz);
  if (f->f == stdout) {
    if (fflush(stdout) != 0) not_written(f->path);
    return;
  }
  if (fclose(f->f) != 0) not_written(f->path);
  if (!f->to) return;
  if (!cli.unfinished || !move_over(cli.unfinished, f->to)) not_written(f->path);
  free(cli.unfinished);
  cli.unfinished = NULL;
}
