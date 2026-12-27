// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// A model formula's text as a tree, and a tree as text.
//
// Written from plans/formula_spec.md (section 3) and its test vectors only:
// see formula.h.

#include "formula.h"
#include "formula_letters.h"

#include <stdio.h>   // snprintf


//======================================================
// Text that grows.
//======================================================
// Always room for the 0 that ends it.
static void make_room (mi_text_t *t, size_t n) {
  if (t->n + n < t->cap) return;
  size_t cap = 2 * (t->n + n) + 32;
  char  *now = (char *) mi_alloc(cap, 1);
  if (t->n) memcpy(now, t->s, t->n);
  t->s   = now;
  t->cap = cap;
}

void mi_text_add (mi_text_t *t, const char *s, size_t n) {
  make_room(t, n);
  if (n) memcpy(t->s + t->n, s, n);
  t->n += n;
}

void mi_text_adds (mi_text_t *t, const char *s) { mi_text_add(t, s, strlen(s)); }

const char *mi_text_end (mi_text_t *t) {
  make_room(t, 0);
  t->s[t->n] = '\0';
  return t->s;
}

static const char *text_of (const char *s, size_t n) {
  mi_text_t t = { NULL, 0, 0 };
  mi_text_add(&t, s, n);
  return mi_text_end(&t);
}


//======================================================
// Errors.
//======================================================
int mi_formula_fail (mi_formula_err_t *err, int kind, const char *arg, const char *text) {
  err->kind      = kind;
  err->text      = text;
  err->arg       = arg;
  err->cls       = NULL;
  err->columns   = NULL;
  err->n_columns = 0;
  err->samples   = NULL;
  err->n_samples = 0;
  return kind;
}

MI_NORET void mi_formula_raise (const mi_formula_err_t *err) {
  mi_condition_t c = { err->text, err->cls, err->arg, NULL, NULL, 0, 0 };
  if (err->n_samples) c.samples = mi_node_wrap(NULL, MI_T_STRING, err->samples, (size_t) err->n_samples);
  if (err->n_columns) c.columns = mi_node_wrap(NULL, MI_T_STRING, err->columns, (size_t) err->n_columns);
  mi_raise(&c);
}


//======================================================
// Characters. A name's letters beyond ASCII are those of
// formula_letters.h: not iswalpha()'s, which are the
// machine's.
//======================================================

// The character at s (not at its end), its length in *len: 0 when it is no
// UTF-8.
static uint32_t utf8_at (const char *s, int *len) {
  const unsigned char *u = (const unsigned char *) s;
  uint32_t c = u[0];
  int      n = c < 0x80 ? 1 : c >= 0xC2 && c < 0xE0 ? 2 : c >= 0xE0 && c < 0xF0 ? 3 : c >= 0xF0 && c < 0xF5 ? 4 : 0;
  *len = n;
  if (n < 2) return c;
  c &= 0xFFu >> (n + 1);
  for (int k = 1; k < n; k++) {
    if ((u[k] & 0xC0) != 0x80) { *len = 0; return 0; }
    c = c << 6 | (u[k] & 0x3F);
  }
  if ((n == 3 && (c < 0x800 || (c >= 0xD800 && c < 0xE000))) || (n == 4 && (c < 0x10000 || c > 0x10FFFF))) *len = 0;
  return c;
}

static int is_digit (uint32_t c) { return c >= '0' && c <= '9'; }

static int is_letter (uint32_t c) {
  if (c < 0x80) return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z');
  int lo = 0, hi = N_LETTERS;   // The first range that does not end before c.
  while (lo < hi) {
    int mid = lo + (hi - lo) / 2;
    if (LETTERS[mid][1] < c) lo = mid + 1; else hi = mid;
  }
  return lo < N_LETTERS && LETTERS[lo][0] <= c;
}

// How many bytes from s on make a name, or 0.
static int name_length (const char *s) {
  int      len;
  uint32_t c = utf8_at(s, &len);
  if (!len || !(is_letter(c) || c == '.') || (c == '.' && is_digit((unsigned char) s[1]))) return 0;
  int n = 0;
  while (len && (is_letter(c) || is_digit(c) || c == '.' || c == '_')) {
    n += len;
    c  = utf8_at(s + n, &len);
  }
  return n;
}

// What a reserved word is: a constant (MI_E_*), -1 for one of the
// language's, or 0 for a word that is not reserved.
static int reserved (const char *s) {
  static const struct { const char *word; int op; } WORDS[] = {
    { "if",       -1 }, { "else",  -1 }, { "repeat", -1 }, { "while", -1 }, { "function", -1 },
    { "for",      -1 }, { "in",    -1 }, { "next",   -1 }, { "break", -1 },
    { "TRUE",     MI_E_TRUE }, { "FALSE", MI_E_FALSE }, { "NULL", MI_E_NULL },
    { "Inf",      MI_E_NA }, { "NaN",      MI_E_NA }, { "NA",          MI_E_NA }, { "NA_integer_",   MI_E_NA },
    { "NA_real_", MI_E_NA }, { "NA_complex_", MI_E_NA }, { "NA_character_", MI_E_NA } };
  for (size_t k = 0; k < sizeof(WORDS) / sizeof(WORDS[0]); k++)
    if (strcmp(WORDS[k].word, s) == 0) return WORDS[k].op;
  return 0;
}

int mi_name_is_syntactic (const char *name) {
  int n = name_length(name);
  return n > 0 && !name[n] && !reserved(name);
}

const char *mi_name_code (const char *name) {
  if (mi_name_is_syntactic(name)) return name;
  static const char ESCAPED[] = "\a\b\f\n\r\t\v`\\", AS[] = "abfnrtv`\\";
  mi_text_t t = { NULL, 0, 0 };
  mi_text_adds(&t, "`");
  for (const char *s = name; *s; s++) {
    const char   *at = strchr(ESCAPED, *s);
    unsigned char c  = (unsigned char) *s;
    if (at) {
      mi_text_adds(&t, "\\");
      mi_text_add(&t, AS + (at - ESCAPED), 1);
    }
    else if (c < 32 || c == 127) {
      char o[4] = { '\\', (char) ('0' + (c >> 6)), (char) ('0' + (c >> 3 & 7)), (char) ('0' + (c & 7)) };
      mi_text_add(&t, o, 4);
    }
    else mi_text_add(&t, s, 1);
  }
  mi_text_adds(&t, "`");
  return mi_text_end(&t);
}

const char *mi_name_list (const char *const *names, int n) {
  mi_text_t t = { NULL, 0, 0 };
  for (int k = 0; k < n && k < 5; k++) {
    if (k) mi_text_adds(&t, ", ");
    mi_text_adds(&t, "'");
    mi_text_adds(&t, names[k] ? names[k] : "NA");
    mi_text_adds(&t, "'");
  }
  if (n > 5) {
    char more[32];
    snprintf(more, sizeof(more), ", and %d more", n - 5);
    mi_text_adds(&t, more);
  }
  return mi_text_end(&t);
}


//======================================================
// Nodes.
//======================================================
mi_expr_t *mi_expr_new (int op, mi_expr_t *l, mi_expr_t *r) {
  mi_expr_t *e = (mi_expr_t *) mi_alloc(1, sizeof(mi_expr_t));
  memset(e, 0, sizeof(*e));
  e->op  = op;
  e->l   = l;
  e->r   = r;
  e->src = "";
  return e;
}

mi_expr_t *mi_expr_name (const char *name) {
  mi_expr_t *e = mi_expr_new(MI_E_NAME, NULL, NULL);
  e->name = name;
  return e;
}

int mi_expr_is_binary (const mi_expr_t *e) {
  return e->op >= MI_E_TILDE && e->op <= MI_E_POW && e->l;
}

const mi_expr_t *mi_expr_spine (const mi_expr_t *e, const mi_expr_t ***spine, int *n) {
  int m = 0;
  for (const mi_expr_t *x = e; mi_expr_is_binary(x); x = x->l) m++;
  *n     = m;
  *spine = m ? (const mi_expr_t **) mi_alloc((size_t) m, sizeof(mi_expr_t *)) : NULL;
  while (m) { (*spine)[--m] = e; e = e->l; }
  return e;
}


//======================================================
// Tokens.
//======================================================
enum {
  T_END, T_ERROR, T_NEWLINE, T_SEMICOLON,
  T_NUMBER, T_NAME, T_WORD, T_STRING,   // T_WORD: a constant (`op`)
  T_OP,                                 // An operator of a formula's (`op`)
  T_OTHER,                              // One of R's others: > < == & ...
  T_NOT, T_LPAREN, T_RPAREN, T_COMMA, T_LSQUARE, T_RSQUARE, T_LBRACE, T_RBRACE,
  T_EQUALS, T_DOLLAR, T_COLONS          // =   $ @   :: :::
};

typedef struct {
  int         type, op;
  const char *at;         // Where it starts, and
  int         len;        // its length.
  const char *name;       // T_NAME, T_WORD
  double      num;        // T_NUMBER
  int         whole;
} token_t;

typedef struct {
  const char *s;          // What is still to be read.
  const char *end;        // Where the last token taken ended.
  token_t     tok;        // The next one.
  int         inside;     // How many ( or [ are open: newlines are space.
  int         depth;      // Of the recursion.
} parser_t;

// Deeper than any formula, and well within any thread's stack.
#define MAX_DEPTH 400

static void token (parser_t *p, int type, int op, int len) {
  p->tok.type = type;
  p->tok.op   = op;
  p->tok.at   = p->s;
  p->tok.len  = len;
  p->s       += len;
}

static int hex_digit (char c) {
  return is_digit((unsigned char) c) ? c - '0' : c >= 'a' && c <= 'f' ? c - 'a' + 10 : c >= 'A' && c <= 'F' ? c - 'A' + 10 : -1;
}

static void read_number (parser_t *p) {
  const char *s = p->s;
  double      x = 0;
  if (s[0] == '0' && (s[1] == 'x' || s[1] == 'X')) {
    // Not strtod(), which on older Windows knows no hexadecimals.
    s += 2;
    if (hex_digit(*s) < 0) { token(p, T_ERROR, 0, 0); return; }   // (A point or an exponent, which R has, is an error too.)
    for (; hex_digit(*s) >= 0; s++) x = 16 * x + hex_digit(*s);
  }
  else {
    while (is_digit((unsigned char) *s)) s++;
    if (*s == '.') for (s++; is_digit((unsigned char) *s); s++);
    if (*s == 'e' || *s == 'E') {
      s++;
      if (*s == '+' || *s == '-') s++;
      if (!is_digit((unsigned char) *s)) { token(p, T_ERROR, 0, 0); return; }
      while (is_digit((unsigned char) *s)) s++;
    }
    x = strtod(text_of(p->s, (size_t) (s - p->s)), NULL);
  }
  p->tok.num   = x;
  p->tok.whole = *s == 'L' && x == floor(x);   // (An L after a fraction changes nothing, as in R.)
  if (*s == 'L') s++;
  int len;
  uint32_t c = utf8_at(s, &len);
  if (!len || is_letter(c) || is_digit(c) || c == '.' || c == '_') { token(p, T_ERROR, 0, 0); return; }   // 2a
  token(p, T_NUMBER, 0, (int) (s - p->s));
}

// A name in backticks, or a string: to the next `quote`.
static void read_quoted (parser_t *p, char quote) {
  mi_text_t   t = { NULL, 0, 0 };
  const char *s = p->s + 1;
  while (*s && *s != quote) {
    char c = *s++;
    if (c == '\\') {
      static const char FROM[] = "abfnrtv\\`\"'", TO[] = "\a\b\f\n\r\t\v\\`\"'";
      const char *at = *s ? strchr(FROM, *s) : NULL;
      int         v  = 0, k = 0;
      if (at) { v = TO[at - FROM]; s++; }
      else if (*s >= '0' && *s <= '7') for (; k < 3 && *s >= '0' && *s <= '7'; k++) v = 8 * v + (*s++ - '0');
      else if (*s == 'x') for (s++; k < 2 && hex_digit(*s) >= 0; k++) v = 16 * v + hex_digit(*s++);
      else if (*s == '\n') { v = '\n'; s++; }
      // An escape that is no character (\0, \q), or none of ASCII's (\xe9:
      // R has a byte there that is no UTF-8), is an error. A string's \u is
      // of no interest: no formula of mieco's has a string.
      else if (quote != '`' && *s) { v = '?'; s++; }
      if (v < 1 || (v > 127 && quote == '`')) { token(p, T_ERROR, 0, 0); return; }
      c = (char) v;
    }
    mi_text_add(&t, &c, 1);
  }
  if (!*s || (quote == '`' && !t.n)) { token(p, T_ERROR, 0, 0); return; }
  p->tok.name = mi_text_end(&t);
  token(p, quote == '`' ? T_NAME : T_STRING, 0, (int) (s + 1 - p->s));
}

// Reads the next token into p->tok.
static void next (parser_t *p) {

  p->end = p->tok.at ? p->tok.at + p->tok.len : p->s;
  for (;;) {
    // (A carriage return is an error, as in R.)
    while (*p->s == ' ' || *p->s == '\t' || *p->s == '\f' || (*p->s == '\n' && p->inside)) p->s++;
    if (*p->s != '#') break;
    while (*p->s && *p->s != '\n') p->s++;
  }

  const char *s = p->s;
  char        c = s[0], d = c ? s[1] : 0;
  switch (c) {
    case 0:    token(p, T_END,       0, 0); return;
    case '\n': token(p, T_NEWLINE,   0, 1); return;
    case ';':  token(p, T_SEMICOLON, 0, 1); return;
    case '(':  token(p, T_LPAREN,    0, 1); return;
    case ')':  token(p, T_RPAREN,    0, 1); return;
    case '[':  token(p, T_LSQUARE,   0, 1); return;
    case ']':  token(p, T_RSQUARE,   0, 1); return;
    case '{':  token(p, T_LBRACE,    0, 1); return;
    case '}':  token(p, T_RBRACE,    0, 1); return;
    case ',':  token(p, T_COMMA,     0, 1); return;
    case '$':
    case '@':  token(p, T_DOLLAR,    0, 1); return;
    case '~':  token(p, T_OP, MI_E_TILDE, 1); return;
    case '+':  token(p, T_OP, MI_E_PLUS,  1); return;
    case '-':  // (R's arrow, a -> b, is looser than ~: no formula.)
      if (d == '>') token(p, T_ERROR, 0, 0); else token(p, T_OP, MI_E_MINUS, 1);
      return;
    case '*':  token(p, T_OP, d == '*' ? MI_E_POW : MI_E_MUL, d == '*' ? 2 : 1); return;
    case '^':  token(p, T_OP, MI_E_POW,   1); return;
    case '/':  token(p, T_OP, MI_E_DIV,   1); return;
    case ':':
      if (d == ':')      token(p, T_COLONS, 0, s[2] == ':' ? 3 : 2);
      else if (d == '=') token(p, T_ERROR, 0, 0);
      else               token(p, T_OP, MI_E_COLON, 1);
      return;
    case '|':
      if (d == '>') token(p, T_ERROR, 0, 0);
      else          token(p, T_OP, d == '|' ? MI_E_BAR2 : MI_E_BAR, d == '|' ? 2 : 1);
      return;
    case '&':  token(p, T_OTHER, 0, d == '&' ? 2 : 1); return;
    case '>':  token(p, T_OTHER, 0, d == '=' ? 2 : 1); return;
    case '<':
      if (d == '-' || d == '<') token(p, T_ERROR, 0, 0); else token(p, T_OTHER, 0, d == '=' ? 2 : 1);
      return;
    case '=':
      if (d == '=') token(p, T_OTHER, 0, 2); else token(p, T_EQUALS, 0, 1);
      return;
    case '!':
      if (d == '=') token(p, T_OTHER, 0, 2); else token(p, T_NOT, 0, 1);
      return;
    case '%': {
      int n = 1;
      while (s[n] && s[n] != '%' && s[n] != '\n') n++;
      if (s[n] != '%') { token(p, T_ERROR, 0, 0); return; }
      n++;
      if (n == 4 && strncmp(s, "%in%", 4) == 0) token(p, T_OP, MI_E_IN,   n);
      else if (n == 2)                          token(p, T_OP, MI_E_MOD,  n);
      else if (n == 3 && s[1] == '/')           token(p, T_OP, MI_E_IDIV, n);
      else                                      token(p, T_OTHER, MI_E_IN, n);
      return;
    }
    case '`': case '\'': case '"': read_quoted(p, c); return;
  }

  if (is_digit((unsigned char) c) || (c == '.' && is_digit((unsigned char) d))) { read_number(p); return; }

  int n = name_length(s);
  if (!n) { token(p, T_ERROR, 0, 0); return; }
  p->tok.name = text_of(s, (size_t) n);
  int word = reserved(p->tok.name);
  token(p, word < 0 ? T_ERROR : word ? T_WORD : T_NAME, word, n);
}


//======================================================
// The grammar: section 3.3's table, tightest last. What
// R has beyond it (x > 2, d$x, x[1], {x}) is read
// loosely, as MI_E_OTHER: enough to tell a formula that
// mieco's grammar does not hold from no formula at all,
// and to say which part it is. A function that finds an
// error returns NULL, and so do all that called it.
//======================================================
enum { P_TILDE = 1, P_BAR, P_AND, P_NOT, P_COMPARE, P_PLUS, P_TIMES, P_SPECIAL, P_COLON, P_SIGN, P_POWER };

static int precedence (const token_t *t) {
  if (t->type == T_OTHER) return t->op == MI_E_IN ? P_SPECIAL : t->at[0] == '&' ? P_AND : P_COMPARE;
  if (t->type != T_OP) return 0;
  switch (t->op) {
    case MI_E_TILDE: return P_TILDE;
    case MI_E_BAR:  case MI_E_BAR2:  return P_BAR;
    case MI_E_PLUS: case MI_E_MINUS: return P_PLUS;
    case MI_E_MUL:  case MI_E_DIV:   return P_TIMES;
    case MI_E_IN:   case MI_E_MOD: case MI_E_IDIV: return P_SPECIAL;
    case MI_E_COLON: return P_COLON;
    default:         return P_POWER;
  }
}

static mi_expr_t *parse_expr (parser_t *p, int least);

// Marks where a node stands in the text: from `at` to the last token taken.
static mi_expr_t *placed (parser_t *p, mi_expr_t *e, const char *at) {
  e->src = at;
  e->len = (int) (p->end - at);
  return e;
}

static void add_arg (mi_expr_t *e, mi_expr_t *a, int *cap) {
  if (e->n_args == *cap) {
    *cap = 2 * *cap + 4;
    mi_expr_t **now = (mi_expr_t **) mi_alloc((size_t) *cap, sizeof(mi_expr_t *));
    if (e->n_args) memcpy(now, e->args, (size_t) e->n_args * sizeof(mi_expr_t *));
    e->args = now;
  }
  e->args[e->n_args++] = a;
}

// The name of the argument that e's last is given by: f(k = 6).
static void name_arg (mi_expr_t *e, const char *name) {
  const char **now = (const char **) mi_alloc((size_t) e->n_args, sizeof(char *));
  for (int k = 0; k < e->n_args; k++) now[k] = k == e->n_args - 1 ? name : e->arg_names ? e->arg_names[k] : NULL;
  e->arg_names = now;
}

static void skip_newlines (parser_t *p) {
  while (p->tok.type == T_NEWLINE) next(p);
}

// ( ... ) or [ ... ] after a function or an object: `close` ends it. The
// opening one is the next token.
static int parse_args (parser_t *p, mi_expr_t *e, int close) {
  int cap = e->n_args;
  p->inside++;
  next(p);
  if (p->tok.type != close) for (;;) {
    if (p->tok.type == T_COMMA || p->tok.type == close) e->odd = 1;   // f(a, )
    else {
      mi_expr_t  *a    = NULL;
      const char *name = NULL;
      if (p->tok.type == T_NAME || p->tok.type == T_STRING) {   // f(k = 6)
        parser_t was = *p;
        name = p->tok.name;
        next(p);
        if (p->tok.type == T_EQUALS) {
          next(p);
          if (p->tok.type == T_COMMA || p->tok.type == close) { e->odd = 1; goto comma; }
        }
        else {
          *p   = was;
          name = NULL;
        }
      }
      a = parse_expr(p, P_TILDE);
      if (!a) return 0;
      add_arg(e, a, &cap);
      if (name || e->arg_names) name_arg(e, name);
    }
    comma:
    if (p->tok.type == close) break;
    if (p->tok.type != T_COMMA) return 0;
    next(p);
  }
  p->inside--;
  next(p);
  return 1;
}

static mi_expr_t *parse_primary (parser_t *p) {

  const char *at = p->tok.at;
  mi_expr_t  *e  = NULL;
  int         cap = 0;

  switch (p->tok.type) {
    case T_NUMBER:
      e        = mi_expr_new(MI_E_NUMBER, NULL, NULL);
      e->num   = p->tok.num;
      e->whole = p->tok.whole;
      next(p);
      break;
    case T_NAME:
    case T_STRING:
    case T_WORD:
      e       = mi_expr_new(p->tok.type == T_NAME ? MI_E_NAME : p->tok.type == T_STRING ? MI_E_STRING : p->tok.op, NULL, NULL);
      e->name = p->tok.name;
      next(p);
      break;
    case T_LPAREN: {
      p->inside++;
      next(p);
      mi_expr_t *in = parse_expr(p, P_TILDE);
      if (!in || p->tok.type != T_RPAREN) return NULL;
      p->inside--;
      next(p);
      e = mi_expr_new(MI_E_PAREN, in, NULL);
      break;
    }
    case T_LBRACE: {
      int was   = p->inside;
      p->inside = 0;
      e         = mi_expr_new(MI_E_OTHER, NULL, NULL);
      next(p);
      for (;;) {
        while (p->tok.type == T_NEWLINE || p->tok.type == T_SEMICOLON) next(p);
        if (p->tok.type == T_RBRACE) break;
        mi_expr_t *a = parse_expr(p, P_TILDE);
        if (!a) return NULL;
        add_arg(e, a, &cap);
        if (p->tok.type != T_NEWLINE && p->tok.type != T_SEMICOLON && p->tok.type != T_RBRACE) return NULL;
      }
      p->inside = was;
      next(p);
      break;
    }
    default: return NULL;
  }
  placed(p, e, at);

  for (;;) {
    mi_expr_t *was = e;
    if (p->tok.type == T_LPAREN) {
      int call = was->op == MI_E_NAME || was->pkg;
      e = mi_expr_new(call ? MI_E_CALL : MI_E_OTHER, NULL, NULL);
      if (call) { e->name = was->name; e->pkg = was->pkg; }
      else { cap = 0; add_arg(e, was, &cap); }
      if (!parse_args(p, e, T_RPAREN)) return NULL;
    }
    else if (p->tok.type == T_LSQUARE) {
      int two = *p->s == '[';
      e   = mi_expr_new(MI_E_OTHER, NULL, NULL);
      cap = 0;
      add_arg(e, was, &cap);
      if (two) { p->inside++; next(p); }
      if (!parse_args(p, e, T_RSQUARE)) return NULL;
      if (two) {
        // The second ] was read when the first was taken.
        if (p->tok.type != T_RSQUARE) return NULL;
        p->inside--;
        next(p);
      }
    }
    else if (p->tok.type == T_DOLLAR || p->tok.type == T_COLONS) {
      e   = mi_expr_new(MI_E_OTHER, NULL, NULL);
      cap = 0;
      // What is left of :: is a package, no column.
      if (p->tok.type == T_DOLLAR) add_arg(e, was, &cap);
      else if (p->tok.len == 2 && was->op == MI_E_NAME && *p->s != '(') e->pkg = was->name;   // splines::ns
      next(p);
      skip_newlines(p);
      if (p->tok.type == T_LPAREN) {
        mi_expr_t *in = parse_primary(p);
        if (!in) return NULL;
        add_arg(e, in, &cap);
      }
      else if (p->tok.type == T_NAME || p->tok.type == T_STRING) {
        if (e->pkg) e->name = p->tok.name;
        next(p);
      }
      else return NULL;
    }
    else return e;
    placed(p, e, at);
  }
}

static mi_expr_t *parse_operand (parser_t *p) {
  skip_newlines(p);
  const char *at = p->tok.at;
  int         op = p->tok.type == T_OP ? p->tok.op : -1;
  if (op == MI_E_PLUS || op == MI_E_MINUS || op == MI_E_TILDE) {
    next(p);
    mi_expr_t *a = parse_expr(p, op == MI_E_TILDE ? P_TILDE + 1 : P_SIGN);
    if (!a) return NULL;
    mi_expr_t *e = op == MI_E_TILDE ? mi_expr_new(MI_E_TILDE, NULL, a)
                 : mi_expr_new(op == MI_E_PLUS ? MI_E_PLUS1 : MI_E_MINUS1, a, NULL);
    return placed(p, e, at);
  }
  if (p->tok.type == T_NOT) {
    next(p);
    mi_expr_t *a = parse_expr(p, P_NOT);
    if (!a) return NULL;
    mi_expr_t *e   = mi_expr_new(MI_E_OTHER, NULL, NULL);
    int        cap = 0;
    add_arg(e, a, &cap);
    return placed(p, e, at);
  }
  return parse_primary(p);
}

// An expression of operators that bind at least as tightly as `least`.
static mi_expr_t *parse_expr (parser_t *p, int least) {

  if (p->depth >= MAX_DEPTH) return NULL;
  p->depth++;
  mi_expr_t *e = parse_operand(p);
  while (e) {
    int prec = precedence(&p->tok), op = p->tok.op, other = p->tok.type == T_OTHER;
    if (prec < least || !prec) break;
    next(p);
    // (Two ~ associate to the left, as the others.)
    mi_expr_t *l = e, *r = parse_expr(p, prec == P_POWER ? prec : prec + 1);
    if (!r) { e = NULL; break; }
    if (other) {
      int cap = 0;
      e = mi_expr_new(MI_E_OTHER, NULL, NULL);
      add_arg(e, l, &cap);
      add_arg(e, r, &cap);
    }
    else e = mi_expr_new(op, l, r);
    placed(p, e, l->src);
  }
  p->depth--;
  return e;
}

int mi_formula_parse (const char *text, mi_formula_t *f, mi_formula_err_t *err) {

  static const char *const NO_FORMULA = "`formula` must be a formula, such as `~ a + b`.";
  memset(f, 0, sizeof(*f));
  size_t n = text ? strlen(text) : 0;
  if (!text || n > INT_MAX) return mi_formula_fail(err, MI_F_PARSE, "formula", NO_FORMULA);
  for (size_t k = 0; k < n; ) {
    int len;
    (void) utf8_at(text + k, &len);
    if (!len) return mi_formula_fail(err, MI_F_PARSE, "formula", NO_FORMULA);
    k += (size_t) len;
  }

  parser_t p;
  memset(&p, 0, sizeof(p));
  f->text = p.s = text_of(text, n);
  next(&p);
  mi_expr_t *e = parse_expr(&p, P_TILDE);
  if (e) skip_newlines(&p);
  if (!e || p.tok.type != T_END || e->op != MI_E_TILDE) return mi_formula_fail(err, MI_F_PARSE, "formula", NO_FORMULA);
  f->lhs = e->l;
  f->rhs = e->r;
  return MI_F_OK;
}


//======================================================
// A tree as text (section 3.3).
//======================================================

// A number of at most 15 significant digits, as few as give the same 15: in
// fixed notation unless the scientific one is shorter. The digits come from
// one format whose result C fixes, and are laid out here.
static void add_number (mi_text_t *t, double x) {

  if (!mi_isfinite(x)) { mi_text_adds(t, "Inf"); return; }   // 1e999
  if (x == 0)          { mi_text_adds(t, "0");   return; }

  char buf[40], digits[16];
  snprintf(buf, sizeof(buf), "%.14e", x);        // d.dddddddddddddde+dd
  digits[0] = buf[0];
  memcpy(digits + 1, buf + 2, 14);
  int n = 15, e = atoi(strchr(buf, 'e') + 1);
  while (n > 1 && digits[n - 1] == '0') n--;

  int big   = abs(e) >= 100;
  int after = n - 1 - e > 0 ? n - 1 - e : 0;     // Digits after the point,
  int fixed = (e > 0 ? e : 0) + 1 + (after ? after + 1 : 0);
  int sci   = n + (n > 1) + 4 + big;

  if (fixed <= sci) {
    for (int k = e < 0 ? e : 0; k < n || k <= e; k++) {
      if (k == (e < 0 ? e + 1 : e + 1)) mi_text_adds(t, ".");
      mi_text_add(t, k >= 0 && k < n ? digits + k : "0", 1);
    }
  }
  else {
    mi_text_add(t, digits, 1);
    if (n > 1) { mi_text_adds(t, "."); mi_text_add(t, digits + 1, (size_t) n - 1); }
    snprintf(buf, sizeof(buf), "e%c%02d", e < 0 ? '-' : '+', abs(e));
    mi_text_adds(t, buf);
  }
}

static const char *const OPERATOR[] = {   // From MI_E_TILDE on.
  " ~ ", " | ", " || ", " + ", " - ", " * ", "/", " %in% ", "%%", "%/%", ":", "^" };

static void add_expr (mi_text_t *t, const mi_expr_t *e, int keep_l) {

  const mi_expr_t **spine;
  int n;
  e = mi_expr_spine(e, &spine, &n);

  switch (e->op) {
    case MI_E_NAME:   mi_text_adds(t, mi_name_code(e->name)); break;
    case MI_E_NUMBER: add_number(t, e->num); if (keep_l && e->whole) mi_text_adds(t, "L"); break;
    case MI_E_TRUE: case MI_E_FALSE: case MI_E_NULL: case MI_E_NA:
                      mi_text_adds(t, e->name); break;
    case MI_E_PAREN:  mi_text_adds(t, "("); add_expr(t, e->l, keep_l); mi_text_adds(t, ")"); break;
    case MI_E_PLUS1:  mi_text_adds(t, "+"); add_expr(t, e->l, keep_l); break;
    case MI_E_MINUS1: mi_text_adds(t, "-"); add_expr(t, e->l, keep_l); break;
    case MI_E_TILDE:  mi_text_adds(t, "~"); add_expr(t, e->r, keep_l); break;
    case MI_E_CALL:
      if (!e->odd) {
        if (e->pkg) { mi_text_adds(t, mi_name_code(e->pkg)); mi_text_adds(t, "::"); }
        mi_text_adds(t, mi_name_code(e->name));
        mi_text_adds(t, "(");
        for (int k = 0; k < e->n_args; k++) {
          if (k) mi_text_adds(t, ", ");
          if (e->arg_names && e->arg_names[k]) { mi_text_adds(t, mi_name_code(e->arg_names[k])); mi_text_adds(t, " = "); }
          add_expr(t, e->args[k], keep_l);
        }
        mi_text_adds(t, ")");
        break;
      }
      // fall through
    default: mi_text_add(t, e->src, (size_t) e->len);
  }

  for (int k = 0; k < n; k++) {
    mi_text_adds(t, OPERATOR[spine[k]->op - MI_E_TILDE]);
    add_expr(t, spine[k]->r, keep_l);
  }
}

const char *mi_expr_text (const mi_expr_t *e, int keep_l) {
  mi_text_t t = { NULL, 0, 0 };
  add_expr(&t, e, keep_l);
  return mi_text_end(&t);
}

const char *mi_formula_text (const mi_formula_t *f) {
  mi_text_t t = { NULL, 0, 0 };
  if (f->lhs) add_expr(&t, f->lhs, 1);
  mi_text_adds(&t, f->lhs ? " ~ " : "~");
  add_expr(&t, f->rhs, 1);
  return mi_text_end(&t);
}

const char *mi_label_column (const char *label) {
  if (label[0] != '`') return label;
  parser_t p;
  memset(&p, 0, sizeof(p));
  p.s = label;
  next(&p);
  return p.tok.type == T_NAME && !*p.s ? p.tok.name : label;
}


//======================================================
// What a tree holds.
//======================================================
// (A missing name, of a column that has none, is "NA", as R prints it.)
int mi_names_find (const mi_names_t *names, const char *name) {
  if (!name) name = "NA";
  for (int k = 0; k < names->n; k++) if (strcmp(names->s[k], name) == 0) return k;
  return -1;
}

void mi_names_add (mi_names_t *names, const char *name) {
  if (!name) name = "NA";
  if (mi_names_find(names, name) >= 0) return;
  if (names->n == names->cap) {
    names->cap = 2 * names->cap + 8;
    const char **now = (const char **) mi_alloc((size_t) names->cap, sizeof(char *));
    if (names->n) memcpy(now, names->s, (size_t) names->n * sizeof(char *));
    names->s = now;
  }
  names->s[names->n++] = name;
}

void mi_expr_names (const mi_expr_t *e, mi_names_t *names) {
  const mi_expr_t **spine;
  int n;
  e = mi_expr_spine(e, &spine, &n);
  if (e->op == MI_E_NAME) mi_names_add(names, e->name);
  if (e->l) mi_expr_names(e->l, names);
  if (e->r) mi_expr_names(e->r, names);
  for (int k = 0; k < e->n_args; k++) mi_expr_names(e->args[k], names);
  for (int k = 0; k < n; k++) mi_expr_names(spine[k]->r, names);
}

// `..1`, `...`: syntactic, but no column's (3.2).
static int is_dots (const char *s) {
  if (strcmp(s, "...") == 0) return 1;
  if (strncmp(s, "..", 2) != 0 || !s[2]) return 0;
  for (s += 2; *s; s++) if (!is_digit((unsigned char) *s)) return 0;
  return 1;
}

const mi_expr_t *mi_expr_outside (const mi_expr_t *e, int arith) {

  const mi_expr_t **spine, *bad = NULL;
  int n;
  const mi_expr_t *x = mi_expr_spine(e, &spine, &n);
  for (int k = n - 1; k >= 0; k--) {
    int op = spine[k]->op, number = op == MI_E_MOD || op == MI_E_IDIV;
    int no = arith ? !number && op != MI_E_PLUS && op != MI_E_MINUS && op != MI_E_MUL && op != MI_E_DIV && op != MI_E_POW
                   : number;
    if (no) return spine[k];
  }

  switch (x->op) {
    case MI_E_NAME:   if (is_dots(x->name)) return x; break;
    case MI_E_NUMBER: break;
    case MI_E_PAREN: case MI_E_PLUS1: case MI_E_MINUS1: bad = mi_expr_outside(x->l, arith); break;
    case MI_E_TILDE:  if (arith) return x; bad = mi_expr_outside(x->r, 0); break;
    case MI_E_CALL:
      if (!arith && !x->odd && !x->pkg && !x->arg_names && strcmp(x->name, "Condition") == 0) {
        for (int k = 0; k < x->n_args && !bad; k++) bad = mi_expr_outside(x->args[k], 0);
        break;
      }
      // offset() stands alone; the functions of formula_functions.c, by their
      // kind.
      if (!x->pkg && strcmp(x->name, "offset") == 0) {
        if (arith || x->odd || x->n_args != 1) return x;
        bad = mi_expr_outside(x->args[0], 1);
        break;
      }
      if (x->odd || !mi_function_fits(x, arith)) return x;
      if (mi_function_values(x)) bad = mi_expr_outside(mi_function_values(x), 1);
      break;
    case MI_E_OTHER: return x;
    default: if (arith) return x;   // A constant or a string: 4.2 has their error.
  }
  for (int k = 0; k < n && !bad; k++) bad = mi_expr_outside(spine[k]->r, arith);
  return bad;
}
