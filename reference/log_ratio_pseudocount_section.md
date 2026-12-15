# documentation

documentation

## Pseudocount

Logs of zero are undefined, so zeros need replacing first. The
pseudocount is added to every value (not only to zeros), as in
`normalize(norm = 'clr')`. With `pseudocount = "auto"` (the default), no
pseudocount is used when `counts` has no zeros; otherwise half the
smallest value above zero, to two significant digits, is, and a message
says so. To avoid a pseudocount, replace the zeros first with
[`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md):
its result has none.

The choice of pseudocount is not neutral: it can distort the results,
especially for sparse tables. See
[`aitchison()`](https://cmmr.github.io/mieco/reference/aitchison.md) for
references.
