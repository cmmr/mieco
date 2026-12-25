# (Build tier.)

# src/fixed_math.h: exp(), log(), log2(), powf(), hypot(), atan2() and the sine
# and cosine of a turn that give the same bits on every platform, which is what
# makes tsne(), umap() and pacmap() do so, TMM's trimming, and the diagrams of
# plot_venn(layout = 'proportional').

fx <- function (fn, x, y = 0 * x)
  .Call(C_fixed_math, match(fn, c('exp', 'log', 'powf', 'hypot', 'sin', 'cos', 'log2', 'atan2', 'qlog')) - 1L, as.double(x), as.double(y))
bits <- function (v) {
  f <- tempfile()
  on.exit(unlink(f))
  writeBin(v, f, endian = 'little')
  unname(tools::md5sum(f))
}

# Arguments that are the same doubles everywhere: whole numbers over powers
# of 2.
i <- 1:20000
x <- (i * 7919) %% 65536 / 1024 - 48    # -48 to 16
p <- (i * 7919) %% 65536 / 4096 + 2^-12 # 0 to 16
u <- (i * 7919) %% 65536 / 65536        # 0 to 1
y <- (i * 104729) %% 65536 / 16384 + 2^-14


# Close to the system's (an error of an ulp or so each). ====

rel <- function (a, b) max(abs(a - b) / pmax(abs(b), 1e-300))
expect_true(rel(fx('exp', x), exp(x)) < 4e-16)
expect_true(rel(fx('log', p), log(p)) < 7e-16)
expect_true(rel(fx('qlog', p), log(p)) < 2.3e-16)
expect_true(rel(fx('log2', p), log2(p)) < 2.3e-16)
expect_true(rel(fx('powf', p, y), p^y) < 1e-7)
expect_true(rel(fx('hypot', x, y), sqrt(x^2 + y^2)) < 5e-16)
expect_true(max(abs(fx('sin', u) - sin(2 * pi * u)), abs(fx('cos', u) - cos(2 * pi * u))) < 1e-15)
expect_true(rel(fx('atan2', x, y), atan2(x, y)) < 7e-16)
expect_true(rel(fx('atan2', y, x), atan2(y, x)) < 7e-16)


# The same bits everywhere: a failure on one platform alone means that its
# results of tsne() and umap() are its own too. ====

expect_identical(bits(fx('exp',   x)),    'a68903cfc1b6477246435064a2f2d3af')
expect_identical(bits(fx('log',   p)),    'be11ff79f27e73a936441bdd1b52dbf7')
expect_identical(bits(fx('qlog',  p)),    '53791975cb69e43fecf2294f2f376efd')
expect_identical(bits(fx('log2',  p)),    '7351f918ffb629948572117f7dbaa9ea')
expect_identical(bits(fx('powf',  p, y)), 'be216cc0cee81df9b747fc3250a2c9c0')
expect_identical(bits(fx('hypot', x, y)), '94c9ed745030cfbf8640fce7f27ce37c')
expect_identical(bits(fx('sin',   u)),    '7cdcc8848912b8ab3e51bec0744fe7eb')
expect_identical(bits(fx('cos',   u)),    'b2d9a4fe169d582f472cae1adbcaa543')


# The ends of their ranges. ====

expect_identical(fx('exp', c(0, 2^-60, -2^-60, Inf, -Inf, 1100, -1100, 710, -750)), c(1, 1, 1, Inf, 0, Inf, 0, Inf, 0))
expect_true(is.nan(fx('exp', NaN)))
e <- c(600, 709.5, -600, -707, -720, -744)   # subnormal from -708.4
expect_equal(fx('exp', e) / exp(e), rep(1, 6), tolerance = 1e-15)
expect_identical(fx('log', c(1, 0, Inf)), c(0, -Inf, Inf))
expect_true(all(is.nan(fx('log', c(-1, NaN)))))
expect_equal(fx('log', c(1e-310, 1e300, 0.7, 1.5)), log(c(1e-310, 1e300, 0.7, 1.5)), tolerance = 1e-15)
expect_identical(fx('qlog', c(1, 0, Inf)), c(0, -Inf, Inf))
expect_true(all(is.nan(fx('qlog', c(-1, NaN)))))
v <- c(1e-310, 2^-1022, 1e300, 0.9374, 0.9376, 1.0646, 1.0648, 0.6874, 0.6876, 1.3749, 1.3751)  # its intervals' ends
expect_equal(fx('qlog', v), log(v), tolerance = 1e-15)
expect_identical(fx('log2', c(1, 0, Inf, 8, 2^-1070)), c(0, -Inf, Inf, 3, -1070))
expect_true(all(is.nan(fx('log2', c(-1, NaN)))))
expect_equal(fx('log2', 1 + 2^-52) * 2^52, 1 / log(2), tolerance = 1e-15)
expect_identical(fx('powf', c(2, 4, 1, 1e30, 1e-30, Inf), c(3, 0.5, 9, 2, 2, 2)), c(8, 2, 1, Inf, 0, Inf))
expect_true(is.nan(fx('powf', NaN, 2)))
expect_identical(fx('hypot', c(3, -4, 0, 3 * 2^900, 3 * 2^-900, 5), c(4, 3, 0, 4 * 2^900, 4 * 2^-900, 0)),
                 c(5, 5, 0, 5 * 2^900, 5 * 2^-900, 5))
expect_identical(fx('sin', c(0, 0.25, 0.5, 0.75)), c(0, 1, 0, -1))
expect_identical(fx('cos', c(0, 0.25, 0.5, 0.75)), c(1, 0, -1, 0))
