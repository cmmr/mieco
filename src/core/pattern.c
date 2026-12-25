// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// A small matcher of patterns, for the messages that mieco reads again
// (split_why(), R/split_reasons.r), the same on every platform: literals, `.`,
// [a-z] and [^a-z], groups with alternatives, `*`, `+` and `?` after one
// character or `?` after a group, `^`, `$`, and `\` before any of these. It
// tries the choices in order and goes back, as Perl does. Written for this.

#include "frame_data.h"

// What is left to match after the end of a group.
typedef struct rest {
  const char  *p, *end;
  struct rest *next;
  int          first;    // The group is the pattern's first.
} rest_t;

typedef struct {
  const char *text;
  const char *group;     // The pattern's first `(`, or NULL.
  const char *from, *to; // What it matched.
  const char *stop;      // Where the match ends.
} match_t;

static int match_any (match_t *m, const char *p, const char *end, const char *s, const rest_t *rest);

// The end of the bracket [..] or the group (..) that begins at p.
static const char *close_of (const char *p, const char *end) {
  if (*p == '[') {
    p += p[1] == '^' ? 3 : 2;
    while (p < end && *p != ']') p++;
    return p + 1;
  }
  int depth = 0;
  for (; p < end; p++) {
    if (*p == '\\') p++;
    else if (*p == '[') p = close_of(p, end) - 1;
    else if (*p == '(') depth++;
    else if (*p == ')' && --depth == 0) return p + 1;
  }
  return end; // # nocov: a pattern without its end
}

// 1 when the one-character pattern p .. q matches c.
static int is_one (const char *p, const char *q, char c) {
  if (!c) return 0;
  if (*p == '.')  return 1;
  if (*p == '\\') return p[1] == c;
  if (*p != '[')  return *p == c;
  int no = p[1] == '^', in = 0;
  for (p += 1 + no; p < q - 1; p++) {
    if (p + 2 < q - 1 && p[1] == '-') { in |= c >= p[0] && c <= p[2]; p += 2; }
    else in |= c == *p;
  }
  return in != no;
}

static int match_all (match_t *m, const char *p, const char *end, const char *s, const rest_t *rest) {

  if (p >= end) {
    if (!rest) { m->stop = s; return 1; }
    const char *was = m->to;
    if (rest->first) m->to = s;
    if (match_all(m, rest->p, rest->end, s, rest->next)) return 1;
    m->to = was;
    return 0;
  }
  if (*p == '^') return s == m->text && match_all(m, p + 1, end, s, rest);
  if (*p == '$') return !*s          && match_all(m, p + 1, end, s, rest);

  const char *q = *p == '(' || *p == '[' ? close_of(p, end) : *p == '\\' ? p + 2 : p + 1;
  char        many = q < end && (*q == '*' || *q == '+' || *q == '?') ? *q : 0;
  const char *next = many ? q + 1 : q;

  if (*p == '(') {
    rest_t      after = { next, end, (rest_t *) rest, p == m->group };
    const char *was   = m->from;
    if (after.first) m->from = s;
    if (match_any(m, p + 1, q - 1, s, &after)) return 1;
    m->from = was;
    return many == '?' && match_all(m, next, end, s, rest);
  }

  size_t n = 0, most = many == '*' || many == '+' ? SIZE_MAX : 1;
  while (n < most && is_one(p, q, s[n])) n++;
  size_t least = many == '*' || many == '?' ? 0 : 1;
  for (;; n--) {
    if (n < least) return 0;
    if (match_all(m, next, end, s + n, rest)) return 1;
    if (n == 0) return 0;
  }
}

// One of the alternatives a|b|c.
static int match_any (match_t *m, const char *p, const char *end, const char *s, const rest_t *rest) {
  for (const char *q = p;; q++) {
    if (q < end && *q == '\\') { q++; continue; }
    if (q < end && (*q == '(' || *q == '[')) { q = close_of(q, end) - 1; continue; }
    if (q < end && *q != '|') continue;
    if (match_all(m, p, q, s, rest)) return 1;
    if (q >= end) return 0;
    p = q + 1;
  }
}

int mi_pattern (const char *pattern, const char *text, int *from, int *to) {
  match_t m = { text, pattern, NULL, NULL, NULL };
  const char *end = pattern + strlen(pattern);
  while (m.group < end && *m.group != '(') {
    if (*m.group == '[') m.group = close_of(m.group, end); else m.group += *m.group == '\\' ? 2 : 1;
  }
  for (const char *s = text;; s++) {
    m.from = m.to = NULL;
    if (match_any(&m, pattern, end, s, NULL)) {
      int group = m.from && m.to;
      if (from) *from = (int) ((group ? m.from : s) - text);
      if (to)   *to   = (int) ((group ? m.to : m.stop) - text);
      return 1;
    }
    if (!*s) return 0;
  }
}
