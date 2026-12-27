# Model Formulas

What the `formula` of a mieco function may hold. mieco reads formulas
and makes their design matrices itself, in its C core, so that one
formula and one table give the same model in R, in Python and on the
command line. It writes them as R does: `~ treatment * log(age)` is what
it is for [`lm()`](https://rdrr.io/r/stats/lm.html), with the same
columns of the same names. R's own functions are not called.

## Details

**Terms.** A formula is one-sided, or its left side is ignored, and
names columns of `data`, never other variables of the R session. A name
that is not syntactic goes in backticks: `` ~ `Body Site` + age ``.

|                    |                                                       |
|--------------------|-------------------------------------------------------|
| Written            | Means                                                 |
| `a + b`            | both terms                                            |
| `a:b`              | their interaction                                     |
| `a * b`            | `a + b + a:b`                                         |
| `a / b`            | `a + a:b`: `b` within `a`                             |
| `a %in% b`         | `a:b`                                                 |
| `(a + b + c)^2`    | the terms and their pairs                             |
| `- a`              | without that term                                     |
| `0 + a`, `a - 1`   | without the intercept                                 |
| `.`                | every column of `data`                                |
| `Condition(a + b)` | what to remove first, where a function's help says so |

and, where a function's help says so, random effects: `(1 | subject)`,
`(day | subject)`.

**Functions.** These, and no others, may be called in a formula:

|  |  |
|----|----|
| Function | Gives |
| `I(x^2)`, `I(a / b)` | arithmetic on numeric columns: `+ - * / ^ %% %/%` and parentheses |
| `log(x)`, `log(x, base)`, [`log2()`](https://rdrr.io/r/base/Log.html), [`log10()`](https://rdrr.io/r/base/Log.html), [`log1p()`](https://rdrr.io/r/base/Log.html), [`exp()`](https://rdrr.io/r/base/Log.html), [`sqrt()`](https://rdrr.io/r/base/MathFun.html), [`abs()`](https://rdrr.io/r/base/MathFun.html) | as in R |
| `scale(x, center, scale)` | centred and divided by its standard deviation; each of the two may be `FALSE` or a number |
| `poly(x, degree)` | orthogonal polynomials, of `degree` columns; with `raw = TRUE`, the powers |
| `ns(x, df, knots, intercept, Boundary.knots)` | a natural cubic spline, as [`splines::ns()`](https://rdrr.io/r/splines/ns.html) |
| `bs(x, df, knots, degree, intercept, Boundary.knots)` | B-splines, as [`splines::bs()`](https://rdrr.io/r/splines/bs.html) |
| `cbind(lat, lon)` | several numeric columns as one variable |
| `factor(x)`, `as.factor(x)` | a numeric column, such as a year, as categories |

`x` may itself hold arithmetic and those of the functions that give one
number per sample, as in `log(n / p)` or `poly(sqrt(depth), 2)`; every
other argument is a constant, written out (`knots = c(7, 14)`, not a
variable that holds the knots). The package may be named, as in
`splines::ns(day, 3)`. Where a function of a sample's value is no
number, as `log(0)`, it is an error.

A call of any other function is an error, that names it. Add its values
to `data` as a column of their own, and name that:

    meta$rank_ph <- rank(meta$ph)
    permanova(dm, ~ rank_ph, meta)

[`offset()`](https://rdrr.io/r/stats/offset.html) is an error too: none
of these models has an offset.

**Categories.** Factors, text and logical columns are categories, coded
by treatment contrasts: a column for every level but the first, the
reference. That goes for ordered factors as well, whatever
`options("contrasts")` says. A factor's levels come in its own order,
those of text in that of its characters' codes (digits, then capitals,
then small letters), whatever the language of the session. For another
reference, make the column a factor with that level first
([`stats::relevel()`](https://rdrr.io/r/stats/relevel.html)).

**The exception** is
[`alpha_gam()`](https://cmmr.github.io/mieco/reference/alpha_gam.md),
whose formula is given to the mgcv package: it takes mgcv's smooth terms
(`s()`, `te()`), offsets, and any function of R's.

## Differences from R

The columns of [`poly()`](https://rdrr.io/r/stats/poly.html), `ns()`,
`bs()` and [`scale()`](https://rdrr.io/r/base/scale.html) are R's to
about 12 digits; the others are the same numbers. (Knots at the ends of
the values, which many equal values can give, are moved inside as R 4.3
and later do.) `factor(x)` takes no other arguments.

## See also

[mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md)
for samples with missing values.

## Examples

``` r

    dm   <- bray(iris[, 1:4])
    permanova(dm, ~ Species + log(Petal.Length), iris, by = 'terms')
#> Permutational multivariate analysis of variance (PERMANOVA) of Bray-Curtis Dissimilarity
#> 
#> F = 627.4, p = 0.001, z = 850.9
#> Permutations: 999 (free)
#> 
#> Model R2 = 0.928. Terms added sequentially (first to last):
#> 
#>                    Df SumOfSqs     R2      F Pr(>F)    
#> Species             2   2.3173 0.8788 891.10  0.001 ***
#> log(Petal.Length)   1   0.1299 0.0492  99.88  0.001 ***
#> Residual          146   0.1898 0.0720                  
#> Total             149   2.6370 1.0000                  
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

    # The same formula as text.
    permanova(dm, '~ Species + log(Petal.Length)', iris, by = 'terms')
#> Permutational multivariate analysis of variance (PERMANOVA) of Bray-Curtis Dissimilarity
#> 
#> F = 627.4, p = 0.001, z = 850.9
#> Permutations: 999 (free)
#> 
#> Model R2 = 0.928. Terms added sequentially (first to last):
#> 
#>                    Df SumOfSqs     R2      F Pr(>F)    
#> Species             2   2.3173 0.8788 891.10  0.001 ***
#> log(Petal.Length)   1   0.1299 0.0492  99.88  0.001 ***
#> Residual          146   0.1898 0.0720                  
#> Total             149   2.6370 1.0000                  
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
```
