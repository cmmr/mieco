// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit

#include "mieco_core.h"
#include "read_tree.h"
#include "text_out.h"   // mi_source_t
#include <limits.h>   // INT_MAX
#include <stdarg.h>   // va_list
#include <stdio.h>    // vsnprintf


/*
 * Newick parser
 * =============
 *
 * The string is scanned twice, front to back, so run time is linear in its
 * length regardless of the tree's shape:
 *
 *   1. count_tree() counts '(' (internal nodes) and ',' (leaves - 1), and
 *      checks that quotes, comments, and parentheses are balanced.
 *      newick_open() calls it, so that the caller can size the output.
 *
 *   2. newick_read() walks the string with an explicit stack (no recursion,
 *      so arbitrarily deep trees are fine), filling in the edge matrix,
 *      edge lengths, and labels.
 *
 * Nodes, leaves, and edges are numbered in the order they are encountered,
 * i.e. pre-order / "cladewise", the same as ape::read.tree().
 *
 * Lexical rules:
 *
 *   - A label may be enclosed in single quotes. Inside quotes every byte is
 *     literal - including ( ) [ ] : ; , ' _ blanks and newlines - except that
 *     two adjacent single quotes ('') represent one literal apostrophe.
 *
 *   - Outside of quotes:
 *       * [...] is a comment and is ignored. Comments may nest, and quotes
 *         inside a comment have no special meaning.
 *       * Blanks around labels and branch lengths are ignored.
 *       * A line break, together with any blanks touching it, is removed
 *         entirely, so a label or number wrapped onto the next line is
 *         rejoined (e.g. "0.1\n  2" is read as "0.12").
 *       * Underscores in labels become spaces, unless `underscores` is TRUE.
 *
 *   - Only the first tree (up to the first ';') is read. A length on the
 *     root edge is accepted but discarded.
 */


typedef struct {
  const char *str;  // the Newick string (not NUL-terminated in our usage)
  size_t      n;    // its length in bytes
  size_t      pos;  // current read position
  int         utf8; // whether str may be UTF-8 (0: one byte per character)
  char       *buf;  // scratch space for the current label or branch length
  size_t      cap;  // capacity of buf, not counting a terminating NUL
  size_t      len;  // number of bytes currently in buf
  const struct mi_source *src;  // the file it is from, or NULL
} parser_t;


#define NO_EDGE ((size_t) -1)

typedef struct {
  size_t node;  // 0-based index of an open internal node
  size_t edge;  // row of the edge leading into it (NO_EDGE for the root)
} frame_t;


MI_NORET static void parse_error(const parser_t *p, size_t pos, const char *fmt, ...) {

  char msg[256];
  va_list args;
  va_start(args, fmt);
  vsnprintf(msg, sizeof(msg), fmt, args);
  va_end(args);

  // Report a 1-based character position rather than a byte offset.
  double chr = 1;
  for (size_t i = 0; i < pos && i < p->n; i++)
    if (!p->utf8 || ((unsigned char) p->str[i] & 0xC0) != 0x80) chr++;

  if (p->src)
    mi_input_error(
      p->src->arg, NULL, "%s: the file \"%s\" can't be read as a tree: Invalid Newick string: %s (at character %.0f).",
      p->src->label, p->src->file, msg, chr );
  mi_error("Invalid Newick string: %s (at character %.0f).", msg, chr);
}


static inline int is_blank   (char c) { return c == ' '  || c == '\t'; }
static inline int is_newline (char c) { return c == '\n' || c == '\r'; }


// Append one byte to the label buffer. count_tree() sizes the buffer to
// the longest possible token, so this check should never fail.
static inline void buf_push(parser_t *p, char c) {
  if (p->len >= p->cap)
    parse_error(p, p->pos, "internal parser mi_error(label buffer overflow)"); // # nocov
  p->buf[p->len++] = c;
}


// p->pos is at a '['. Advance past the matching ']'.
static void skip_comment(parser_t *p) {

  size_t start = p->pos;
  size_t depth = 0;

  do {
    if (p->pos >= p->n)
      parse_error(p, start, "'[' comment is never closed with ']'");
    char c = p->str[p->pos++];
    if      (c == '[') depth++;
    else if (c == ']') depth--;
  } while (depth > 0);
}


// Advance past any blanks, newlines, and comments.
static void skip_ignorable(parser_t *p) {

  while (p->pos < p->n) {
    char c = p->str[p->pos];
    if      (is_blank(c) || is_newline(c)) p->pos++;
    else if (c == '[')                     skip_comment(p);
    else                                   break;
  }
}


// p->pos is at an opening single quote. Advance past the closing quote,
// decoding the label into p->buf when `store` is true.
static void read_quoted(parser_t *p, int store) {

  size_t start = p->pos++;
  p->len = 0;

  for (;;) {

    if (p->pos >= p->n)
      parse_error(
        p, start,
        "quoted label is never closed (write a literal apostrophe "
        "as '' inside a quoted label)" );

    char c = p->str[p->pos++];

    if (c == '\'') {
      if (p->pos < p->n && p->str[p->pos] == '\'') p->pos++; // '' ==> '
      else                                         return;   // closing quote
    }

    if (store) buf_push(p, c);
  }
}


// Read an unquoted label or branch length into p->buf, stopping at the next
// Newick punctuation mark. Comments are dropped, line breaks (and blanks
// touching them) are removed, and trailing blanks are trimmed. The caller
// has already skipped any leading blanks.
static void read_unquoted(parser_t *p) {

  p->len = 0;

  while (p->pos < p->n) {

    char c = p->str[p->pos];

    if (c == '(' || c == ')' || c == ',' || c == ':' || c == ';' || c == '\'')
      break;

    if (c == '[') {
      skip_comment(p);
    }
    else if (c == ']') {
      // Already rejected by count_tree(), which scans the same text first.
      parse_error(p, p->pos, "']' without a matching '['"); // # nocov
    }
    else if (is_newline(c)) {
      while (p->len > 0 && is_blank(p->buf[p->len - 1])) p->len--;
      while (p->pos < p->n && (is_blank(p->str[p->pos]) || is_newline(p->str[p->pos])))
        p->pos++;
    }
    else {
      buf_push(p, c);
      p->pos++;
    }
  }

  while (p->len > 0 && is_blank(p->buf[p->len - 1])) p->len--;
}


// Read an optional label into p->buf (p->len is 0 when there's no label).
static void read_label(parser_t *p, int underscores) {

  skip_ignorable(p);

  if (p->pos < p->n && p->str[p->pos] == '\'') {
    read_quoted(p, 1); // Quoted labels are never altered.
  }
  else {
    read_unquoted(p);
    if (!underscores)
      for (size_t i = 0; i < p->len; i++)
        if (p->buf[i] == '_') p->buf[i] = ' ';
  }
}


// Read an optional ":length". Returns 0 when there is no branch length.
static double read_length(parser_t *p) {

  skip_ignorable(p);
  if (p->pos >= p->n || p->str[p->pos] != ':') return 0;

  size_t start = p->pos++;
  skip_ignorable(p);
  read_unquoted(p);

  if (p->len == 0)
    parse_error(p, start, "missing branch length after ':'");

  p->buf[p->len] = '\0';
  char  *end;
  double x = strtod(p->buf, &end);

  if (end != p->buf + p->len)
    parse_error(p, start + 1, "invalid branch length '%.40s'", p->buf);

  return x;
}


// Pass 1: count internal nodes and leaves in the first tree, and make sure
// that quotes, comments, and parentheses are all properly closed. Also
// finds the deepest nesting of parentheses, and the longest stretch of text
// between two of ( ) , : ; since no label or branch length can be longer.
static void count_tree(
    parser_t *p, size_t *n_nodes, size_t *n_leafs,
    size_t *max_depth, size_t *max_token ) {

  size_t depth = 0, n_open = 0, n_comma = 0, deepest = 0;
  size_t seg_start = p->pos, max_seg = 0;

  while (p->pos < p->n) {

    char c = p->str[p->pos];

    if (c == '\'') { read_quoted(p, 0); continue; }
    if (c == '[')  { skip_comment(p);   continue; }
    if (c == ']')  parse_error(p, p->pos, "']' without a matching '['");
    if (c == ';')  break;

    if (c == '(' || c == ')' || c == ',' || c == ':') {
      if (p->pos - seg_start > max_seg) max_seg = p->pos - seg_start;
      seg_start = p->pos + 1;
    }

    if (c == '(') {
      n_open++;
      if (++depth > deepest) deepest = depth;
    }
    if (c == ',') n_comma++;
    if (c == ')') {
      if (depth == 0)
        parse_error(p, p->pos, "unbalanced parentheses; ')' without a matching '('");
      depth--;
    }

    p->pos++;
  }

  if (depth > 0)
    parse_error(
      p, p->pos, "unbalanced parentheses; %.0f '(' never closed with ')'",
      (double) depth );

  if (p->pos - seg_start > max_seg) max_seg = p->pos - seg_start;

  *n_nodes   = n_open;
  *n_leafs   = n_comma + 1;
  *max_depth = deepest;
  *max_token = max_seg;
}


// Pass 1 of the tree in the n bytes at str, which needn't be NUL-terminated
// and must outlive nw: its size. utf8: 0 if str is in an encoding of one
// byte per character (for the position in an error's message).
void newick_open(newick_t *nw, const char *str, size_t n, int utf8) {
  newick_open_from(nw, str, n, utf8, NULL);
}

// ... from the file `src`: what is wrong with it is then an input error, of
// that file.
void newick_open_from(newick_t *nw, const char *str, size_t n, int utf8, const struct mi_source *src) {

  parser_t p;
  p.src  = src;
  p.str  = str;
  p.n    = n;
  p.pos  = 0;
  p.utf8 = utf8;
  p.buf  = NULL;
  p.cap  = 0;
  p.len  = 0;


  // The tree proper must begin with '(', optionally preceded by comments.
  skip_ignorable(&p);
  if (p.pos >= p.n)
    parse_error(&p, p.pos, "no tree found");
  if (p.str[p.pos] != '(')
    parse_error(&p, p.pos, "a tree must begin with '('");


  // Pass 1: size the output.
  size_t root_pos = p.pos;
  size_t n_nodes, n_leafs, max_depth, max_token;
  count_tree(&p, &n_nodes, &n_leafs, &max_depth, &max_token);

  // R strings are at most INT_MAX bytes, which is too short to trigger this.
  if (n_nodes + n_leafs > INT_MAX)
    parse_error(&p, root_pos, "too many nodes"); // # nocov

  size_t n_edges = n_nodes + n_leafs - 1;


  nw->src       = src;
  nw->str       = str;
  nw->n         = n;
  nw->utf8      = utf8;
  nw->root_pos  = root_pos;
  nw->max_depth = max_depth;
  nw->max_token = max_token;
  nw->n_nodes   = n_nodes;
  nw->n_leafs   = n_leafs;
  nw->n_edges   = n_edges;
}


// Keeps the label in p->buf as `lab`, at the end of nw->text.
static void keep_label(newick_t *nw, const parser_t *p, newick_label_t *lab) {
  memcpy(nw->text + nw->text_len, p->buf, p->len);
  lab->beg      = nw->text_len;
  lab->len      = (int) p->len;
  nw->text_len += p->len;
}


// Pass 2, after newick_open(): fills edge_mtx (n_edges x 2) and
// edge_length_vec (n_edges), as ape's phylo has them, and nw's labels.
void newick_read(newick_t *nw, int underscores, int *edge_mtx, double *edge_length_vec) {

  size_t root_pos  = nw->root_pos;
  size_t n_nodes   = nw->n_nodes, n_leafs = nw->n_leafs, n_edges = nw->n_edges;
  size_t max_depth = nw->max_depth, max_token = nw->max_token;

  parser_t p;
  p.src  = nw->src;
  p.str  = nw->str;
  p.n    = nw->n;
  p.utf8 = nw->utf8;
  p.len  = 0;

  // Labels default to "". Only non-empty labels are written below. Each is
  // a stretch of the string, or shorter, so together they fit in its length.
  nw->text       = (char *)           mi_alloc(nw->n + 1, sizeof(char));
  nw->text_len   = 0;
  nw->node_label = (newick_label_t *) mi_alloc(n_nodes, sizeof(newick_label_t));
  nw->leaf_label = (newick_label_t *) mi_alloc(n_leafs, sizeof(newick_label_t));
  memset(nw->node_label, 0, n_nodes * sizeof(newick_label_t));
  memset(nw->leaf_label, 0, n_leafs * sizeof(newick_label_t));

  memset(edge_mtx,        0, n_edges * 2 * sizeof(int));
  memset(edge_length_vec, 0, n_edges * sizeof(double));

  // Scratch memory; mi_alloc()'s is released automatically, even on error.
  p.cap          = max_token;
  p.buf          = mi_alloc(max_token + 1, sizeof(char));
  frame_t *stack = (frame_t *) mi_alloc(max_depth, sizeof(frame_t));


  // Pass 2: build the tree.
  size_t next_node = 0, next_leaf = 0, next_edge = 0, depth = 0;
  int    expect_child = 1;

  p.pos = root_pos;

  for (;;) {

    skip_ignorable(&p);
    char c = (p.pos < p.n) ? p.str[p.pos] : '\0';


    if (expect_child) {

      if (c == '(') {
        // Open a new internal node.

        if (next_node >= n_nodes || depth >= max_depth ||
            (depth > 0 && next_edge >= n_edges))
          parse_error(&p, p.pos, "internal parser error"); // # nocov

        size_t node = next_node++;
        size_t edge = NO_EDGE;

        if (depth > 0) {
          edge = next_edge++;
          edge_mtx[edge]           = (int) (n_leafs + stack[depth - 1].node + 1);
          edge_mtx[edge + n_edges] = (int) (n_leafs + node + 1);
        }

        stack[depth].node = node;
        stack[depth].edge = edge;
        depth++;
        p.pos++;

        continue; // The first child of this node comes next.
      }

      // Anything else is a leaf, possibly with an empty label.

      if (next_leaf >= n_leafs || next_edge >= n_edges)
        parse_error(&p, p.pos, "internal parser error"); // # nocov

      size_t leaf = next_leaf++;
      size_t edge = next_edge++;
      edge_mtx[edge]           = (int) (n_leafs + stack[depth - 1].node + 1);
      edge_mtx[edge + n_edges] = (int) (leaf + 1);

      read_label(&p, underscores);
      if (p.len > 0)
        keep_label(nw, &p, nw->leaf_label + leaf);

      edge_length_vec[edge] = read_length(&p);

      expect_child = 0;
      continue;
    }


    if (c == ',') {
      // Another child of the current internal node follows.
      p.pos++;
      expect_child = 1;
      continue;
    }


    if (c == ')') {
      // Close the current internal node, then read its label and length.

      if (depth == 0)
        parse_error(&p, p.pos, "internal parser error"); // # nocov

      depth--;
      size_t node = stack[depth].node;
      size_t edge = stack[depth].edge;
      p.pos++;

      read_label(&p, underscores);
      if (p.len > 0)
        keep_label(nw, &p, nw->node_label + node);

      double length = read_length(&p);
      if (edge != NO_EDGE) edge_length_vec[edge] = length;

      if (depth == 0) break; // Closed the root.
      continue;
    }


    // Unreachable for input that passed count_tree(), but be defensive.
    if (p.pos >= p.n || c == ';')
      parse_error(&p, p.pos, "unexpected end of tree"); // # nocov

    if (c == '\'')
      parse_error(&p, p.pos, "unexpected quote; quotes must enclose an entire label");
    if (c == ':')
      parse_error(&p, p.pos, "unexpected ':'; only one branch length is allowed per node");
    if (c == '(')
      parse_error(&p, p.pos, "unexpected '('; expected ',' or ')' first");

    parse_error(&p, p.pos, "unexpected text after a label; expected ',' or ')'");
  }


  // Nothing but comments/whitespace may separate the root from ';'.
  skip_ignorable(&p);
  if (p.pos < p.n && p.str[p.pos] != ';') {
    if (p.str[p.pos] == ',')
      parse_error(
        &p, p.pos,
        "unexpected ',' after the root node; is the tree missing its outermost parentheses?" );
    parse_error(&p, p.pos, "unexpected text after the root node; expected ';'");
  }
}
