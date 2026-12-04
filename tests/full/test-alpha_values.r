# Alpha diversity values, mieco results of kind 'alpha' (R/alpha_values.r):
# the metric's ID and title travel with the values, the values print and
# compute as a plain named vector, and anything made from them is plain.

plain <- function (x) {
  nms <- names(x)
  x   <- as.vector(unclass(x), 'double')
  names(x) <- nms
  x
}

# The values, with the metric's ID and title.
a <- shannon(counts)
expect_true(is_mieco(a, 'alpha'))
expect_identical(class(a), 'mieco')
expect_identical(attr(a, '.mieco')$kind, 'alpha')
expect_identical(attr(a, '.mieco')$fn, 'shannon')
expect_null(attr(a, '.mieco')$plots)
expect_identical(attr(a, 'method'), 'shannon')
expect_identical(attr(a, '.mieco')$title, 'Shannon Diversity Index')
expect_identical(names(a), rownames(counts))
expect_true(is.numeric(a))
expect_identical(alpha_div(counts, 'shannon'), a)

# The history: a step per function, with the arguments given that are not
# the default.
h <- attr(hill(counts, q = 1, margin = 1L), '.mieco')$history
expect_identical(length(h), 1L)
expect_identical(h[[1]]$fn, 'hill')
expect_identical(h[[1]]$args, list(q = 1))
expect_identical(h[[1]]$omitted, 'counts')

# Every metric function names its own metric.
for (id in c('observed', 'chao1', 'simpson', 'inv_simpson', 'pielou', 'berger')) {
  v <- get(id)(counts)
  expect_identical(attr(v, 'method'), id, info = id)
  expect_identical(
    attr(v, '.mieco')$title,
    mieco:::METRICS$name[mieco:::METRICS$id == id], info = id )
}
expect_identical(attr(faith(counts, tree = tree), 'method'), 'faith')
expect_identical(attr(mpd(counts, tree = tree), 'method'), 'mpd')
expect_identical(attr(weighted_mntd(counts, tree = tree), 'method'), 'weighted_mntd')

# Orders in the title: q for the Hill, Renyi and Tsallis families; theta
# for bwpd() only when it isn't the default 0.5.
expect_identical(attr(hill(counts, q = 2), '.mieco')$title, 'Hill Number (q = 2)')
expect_identical(attr(hill(counts, q = 0.5), '.mieco')$title, 'Hill Number (q = 0.5)')
expect_true(endsWith(attr(renyi(counts, q = 1), '.mieco')$title, '(q = 1)'))
expect_true(endsWith(attr(tsallis(counts, q = 3), '.mieco')$title, '(q = 3)'))
expect_true(endsWith(attr(hill_phylo(counts, tree = tree, q = 1), '.mieco')$title, '(q = 1)'))
expect_identical(
  attr(bwpd(counts, tree = tree), '.mieco')$title,
  'Balance-Weighted Phylogenetic Diversity (BWPD)' )
expect_identical(
  attr(bwpd(counts, tree = tree, theta = 0), '.mieco')$title,
  'Balance-Weighted Phylogenetic Diversity (BWPD) (theta = 0)' )

# Printing and formatting: as the plain vector, attributes hidden.
expect_identical(utils::capture.output(print(a)), utils::capture.output(print(plain(a))))
expect_identical(utils::capture.output(a), utils::capture.output(plain(a)))
expect_identical(format(a), format(plain(a)))
expect_identical(format(a, digits = 2), format(plain(a), digits = 2))
out <- utils::capture.output(r <- print(a))
expect_identical(r, a)
expect_false(any(grepl('mieco', out)))

# Arithmetic and maths: plain vectors, with the samples' names.
expect_identical(a * 2, plain(a) * 2)
expect_identical(2 - a, 2 - plain(a))
expect_identical(-a, -plain(a))
expect_identical(a + a, plain(a) + plain(a))
expect_identical(a > 1, plain(a) > 1)
expect_identical(attributes(a > 1), list(names = names(a)))
expect_identical(a == a, plain(a) == plain(a))
expect_identical(log(a), log(plain(a)))
expect_identical(exp(a), exp(plain(a)))
expect_identical(round(a, 2), round(plain(a), 2))
expect_identical(cumsum(a), cumsum(plain(a)))
expect_identical(mean(a), mean(plain(a)))

# Subsets and combinations: plain.
expect_identical(a[1:2], plain(a)[1:2])
expect_identical(attributes(a[1:2]), list(names = names(a)[1:2]))
expect_identical(a[['A']], plain(a)[['A']])
expect_identical(c(a), plain(a))
expect_identical(as.numeric(a), unname(plain(a)))
expect_identical(sort(a), sort(plain(a)))
expect_identical(rev(a), rev(plain(a)))

# In a data frame: a plain column.
d <- data.frame(shannon = a)
expect_identical(d$shannon, unname(plain(a)))
expect_identical(rownames(d), names(a))
# On its own: a sample column and one named after the metric.
expect_identical(names(as.data.frame(a)), c('sample', 'shannon'))
expect_identical(as.data.frame(a)$sample, names(a))
expect_identical(as.data.frame(a)$shannon, unname(plain(a)))

# Tests name their metric for the values, not for the variable holding
# them; plain vectors are still named for their variable.
md   <- data.frame(row.names = rownames(counts), g = c('x', 'x', 'y', 'y'))
adiv <- observed(counts)
expect_identical(alpha_kruskal(adiv, groups = 'g', data = md)$metric, 'observed')
vals <- plain(adiv)
expect_identical(alpha_kruskal(vals, groups = 'g', data = md)$metric, 'vals')
