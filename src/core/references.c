// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What a reference's text says (references.h, which says what this is ported from).

#include "references.h"

const mi_reference_t *mi_reference (const char *key) {
  for (const mi_reference_t *r = MI_REFERENCES; key && r->key; r++) if (strcmp(r->key, key) == 0) return r;
  return NULL;
}

static int is_space (char c) { return c == ' ' || (c >= '\t' && c <= '\r'); }
static int is_digit (char c) { return c >= '0' && c <= '9'; }

static const char *skip_space (const char *s) {
  while (is_space(*s)) s++;
  return s;
}

// The n bytes from `s`, without the spaces at their ends, and without asterisks.
static const char *part (const char *s, size_t n) {
  while (n && is_space(*s)) { s++; n--; }
  while (n && is_space(s[n - 1])) n--;
  mi_text_t t = { NULL, 0, 0 };
  for (size_t k = 0; k < n; k++) if (s[k] != '*') mi_text_add(&t, s + k, 1);
  return mi_text_end(&t);
}

// "*Source*" at `s`: where it ends, or NULL.
static const char *in_italics (const char *s) {
  if (*s != '*' || !s[1] || s[1] == '*') return NULL;
  return strchr(s + 1, '*');
}

void mi_reference_read (const char *text, mi_cited_t *out) {

  static const char DOI[] = "\\doi{";
  memset(out, 0, sizeof(*out));
  out->year = MI_NA_INT;
  const char *doi = strstr(text, DOI), *end = doi ? strchr(doi, '}') : NULL;
  if (end) out->doi = part(doi + sizeof DOI - 1, (size_t) (end - doi) - (sizeof DOI - 1));

  // "Authors (1957a, in press)."
  const char *s = text, *rest = NULL;
  for (; *s && !rest; s++) {
    if (s[0] != ' ' || s[1] != '(' || !is_digit(s[2]) || !is_digit(s[3]) || !is_digit(s[4]) || !is_digit(s[5])) continue;
    const char *close = strchr(s, ')');
    if (!close || close[1] != '.') continue;
    out->authors = part(text, (size_t) (s - text));
    out->year    = atoi(s + 2);
    rest         = skip_space(close + 2);
  }
  if (!rest) return;

  // The title runs to the source in italics, or else to the first period.
  end = in_italics(rest);
  if (end) { out->title = part(rest + 1, (size_t) (end - rest) - 1); return; }
  for (s = rest; *s; s++) {
    if (*s != '.' || s == rest || s[-1] == '.' || !is_space(s[1])) continue;
    const char *from = skip_space(s + 1);
    if (!(end = in_italics(from))) continue;
    out->title  = part(rest, (size_t) (s - rest));
    out->source = part(from + 1, (size_t) (end - from) - 1);
    return;
  }
  out->title = part(rest, strcspn(rest, "."));
}

const char *mi_reference_label (const mi_reference_t *r) {

  mi_cited_t c;
  mi_reference_read(r->text, &c);
  if (!c.authors || c.year == MI_NA_INT) return r->key;

  // Authors stand between ".," and "&": the surname is what comes before the first comma.
  const char *s = c.authors, *who[2] = { NULL, NULL };
  int         n = 0, others = 0;
  while (*s) {
    const char *e = s, *next = NULL;
    for (; *e && !next; e++) {
      const char *a = e;
      if (*a == ',' && e > s && e[-1] == '.' && is_space(a[1])) {   // "J. R., & " or "J. R., "
        next = skip_space(a + 1);
        if (*next == '&' && is_space(next[1])) next = skip_space(next + 1);
        break;
      }
      if (*a == ',') a++;
      if (is_space(*a) && *skip_space(a) == '&' && is_space(skip_space(a)[1])) { next = skip_space(skip_space(a) + 1); break; }
    }
    if (strncmp(s, "et al", 5) == 0) others = 1;
    else if (n++ < 2) {
      size_t len = strcspn(s, ",");
      who[n - 1] = part(s, len < (size_t) (e - s) ? len : (size_t) (e - s));
    }
    s = next ? next : e;
  }
  if (others || n > 2) return mi_text("%s et al. %d", who[0], c.year);
  return n > 1 ? mi_text("%s & %s %d", who[0], who[1], c.year) : mi_text("%s %d", who[0], c.year);
}

const char *mi_reference_text (const char *text, int markdown) {
  static const char *const LINKS[][2] = { { "\\doi{", "https://doi.org/" }, { "\\url{", "" } };
  mi_text_t t = { NULL, 0, 0 };
  for (const char *s = text; *s; ) {
    const char *end = NULL;
    for (int k = 0; k < 2 && !end; k++) {
      size_t n = strlen(LINKS[k][0]);
      if (strncmp(s, LINKS[k][0], n) != 0 || !(end = strchr(s, '}'))) continue;
      if (markdown) mi_text_adds(&t, "<");
      mi_text_adds(&t, LINKS[k][1]);
      mi_text_add(&t, s + n, (size_t) (end - s) - n);
      if (markdown) mi_text_adds(&t, ">");
    }
    if (end) { s = end + 1; continue; }
    if (markdown || *s != '*') mi_text_add(&t, s, 1);
    s++;
  }
  return mi_text_end(&t);
}
