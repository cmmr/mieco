# Builds inst/extdata/example.moxi, the file that read_moxi()'s example and
# tests read: `ex_counts` and `ex_tree`, the genera's lineages and Gram
# stains, and sample metadata that is made up. Its features are the axis
# `16s_cols`, as the package names them after the matrix `16s`. Run from the package root with
# the moxi R package (github.com/cmmr/moxi, folder r) in MOXI_LIB; mieco
# itself never needs it:
#
#     MOXI_LIB=/opt/rlib-moxi Rscript data-raw/example_moxi.r
#
# The time of writing is fixed, so the same moxi package writes the same
# bytes.

library(moxi, lib.loc = Sys.getenv('MOXI_LIB', unset = '/opt/rlib-moxi'))
load('data/ex_counts.rda')
load('data/ex_tree.rda')
counts <- ex_counts
storage.mode(counts) <- 'integer'   # moxi stores doubles as doubles, whole or not

# Columns in the order of `ex_counts`, as everything below.
features <- data.frame(
  stringsAsFactors = FALSE,
  row.names  = c('Streptococcus', 'Bacteroides', 'Corynebacterium', 'Haemophilus', 'Propionibacterium', 'Staphylococcus'),
  Phylum     = c('Firmicutes', 'Bacteroidota', 'Actinobacteriota', 'Proteobacteria', 'Actinobacteriota', 'Firmicutes'),
  Class      = c('Bacilli', 'Bacteroidia', 'Actinobacteria', 'Gammaproteobacteria', 'Actinobacteria', 'Bacilli'),
  Order      = c('Lactobacillales', 'Bacteroidales', 'Corynebacteriales', 'Pasteurellales', 'Propionibacteriales', 'Staphylococcales'),
  Family     = c('Streptococcaceae', 'Bacteroidaceae', 'Corynebacteriaceae', 'Pasteurellaceae', 'Propionibacteriaceae', 'Staphylococcaceae'),
  gram_stain = factor(c('positive', 'negative', 'positive', 'negative', 'positive', 'positive')) )

samples <- data.frame(
  row.names = c('Saliva', 'Gums', 'Nose', 'Stool'),
  habitat   = factor(c('oral', 'oral', 'nasal', 'gut'), levels = c('oral', 'nasal', 'gut')),
  age       = c(34L, 41L, 29L, 38L),
  collected = as.Date(c('2024-03-04', '2024-03-04', '2024-03-05', NA)) )

stopifnot(
  identical(rownames(features), colnames(ex_counts)),
  identical(rownames(samples), rownames(ex_counts)),
  identical(counts + 0, ex_counts) )

x <- moxi_new(
  matrices   = list('16s' = counts),
  samples    = samples,
  features   = features,
  attributes = list(
    title       = 'Genera on four human body sites',
    description = 'The example dataset of the mieco R package. The sample metadata are made up.' ) )
x$matrices[['16s']]$attributes <- list(value_type = 'count', normalization = 'none')
x <- moxi_add_hierarchy(x, c('Phylum', 'Class', 'Order', 'Family'), name = 'taxonomy')
x <- moxi_add_tree(x, ex_tree, name = 'phylogeny')

moxi_write(
  x, 'inst/extdata/example.moxi',
  file_written = as.POSIXct('2026-12-22', tz = 'UTC'),
  file_writer  = 'mieco data-raw/example_moxi.r' )
