# Writes tests/full/expected/prune_tree.rds: trees pruned by ape, and
# picante's and phyloseq's diversity values on pruned trees, for
# test-prune_tree.r, so that the tests need no reference package. Run from
# the package root, with ape, picante and phyloseq (and mieco, for the
# comparison printed at the end) installed:
#
#     REF_LIB=/opt/rlib-animal_elephants Rscript data-raw/expected/prune_tree.r
#
# ape 5.8.1, picante 1.8.4 and phyloseq 1.46.0 are GPL: output only, run as
# black boxes; their source was not read.
#
# * ape::keep.tip(tree, tips): the tree pruned with its root moved to the
#   kept tips' most recent common ancestor (prune_tree(root = "mrca")).
#   ape keeps a node that already had one child when no tip is dropped, so
#   ape::collapse.singles() is applied after it, as prune_tree() always
#   merges such nodes.
# * ape::keep.tip(tree, tips, root.edge = k), k the number of branches from
#   the root down to the kept tips' MRCA: the same tree, with the stem in
#   `root.edge` (with collapse.singles(root.edge = TRUE) for a root that
#   already had one child). prune_tree(root = "keep") gives it as a root
#   with one child, the stem as its branch.
# * picante::pd() and picante::mpd() (cophenetic.phylo() distances) on the
#   community table and ape::keep.tip()'s tree, as picante's documentation
#   advises (prune.sample()).
# * phyloseq::UniFrac() (unweighted; weighted, raw and normalized) on
#   phyloseq(otu_table, phy_tree(tree)) with the full tree, which phyloseq
#   prunes to the table's taxa itself. Only on binary rooted trees:
#   phyloseq's UniFrac() is wrong on trees with multifurcations, and roots
#   an unrooted tree at random.
#
# The canonical form of a rooted tree (as in data-raw/expected/
# root_midpoint.r): one row per node in preorder (children in order),
# giving the row of its parent, the smallest tip number below it, its
# numbers of tips and of nodes below it (itself included), the length of
# the branch above it and its label.

suppressMessages({
  library(ape)
  library(picante)
})
lib <- Sys.getenv('REF_LIB', unset = '/opt/rlib-animal_elephants')
invisible(suppressMessages(loadNamespace('phyloseq', lib.loc = lib)))
stopifnot(
  packageVersion('ape') == '5.8.1', packageVersion('picante') == '1.8.4',
  packageVersion('phyloseq', lib.loc = lib) == '1.46.0' )

fmt <- function (x) sprintf('%.17g', x)

canon <- function (tree) {
  ntip <- length(tree$tip.label)
  N    <- ntip + tree$Nnode
  kids <- split(seq_len(nrow(tree$edge)), factor(tree$edge[, 1], levels = seq_len(N)))
  root <- setdiff(tree$edge[, 1], tree$edge[, 2])
  ord  <- integer(0); pe <- integer(N); pe[root] <- NA
  stack <- root
  while (length(stack)) {
    v <- stack[1]; stack <- stack[-1]
    ord <- c(ord, v)
    e <- kids[[v]]
    pe[tree$edge[e, 2]] <- e
    stack <- c(tree$edge[e, 2], stack)
  }
  row <- integer(N); row[ord] <- seq_along(ord)
  mt <- nt <- nn <- integer(N)
  for (v in rev(ord)) {
    if (v <= ntip) { mt[v] <- v; nt[v] <- 1L; nn[v] <- 1L }
    else {
      ch <- tree$edge[kids[[v]], 2]
      mt[v] <- min(mt[ch]); nt[v] <- sum(nt[ch]); nn[v] <- 1L + sum(nn[ch])
    }
  }
  par <- rep(0L, N)
  par[tree$edge[, 2]] <- row[tree$edge[, 1]]
  lab <- c(rep('', ntip), if (is.null(tree$node.label)) rep('', tree$Nnode) else tree$node.label)
  len <- if (is.null(tree$edge.length)) rep(NA_real_, N)
         else ifelse(is.na(pe[ord]), NA_real_, tree$edge.length[pe[ord]])
  data.frame(
    row = row[ord], parent = par[ord], min_tip = mt[ord], n_tips = nt[ord],
    n_nodes = nn[ord], length = len, name = lab[ord], stringsAsFactors = FALSE )
}

# A phylo as Newick, lengths with 17 significant digits.
to_newick <- function (tree) {
  ntip <- length(tree$tip.label)
  kids <- split(seq_len(nrow(tree$edge)), factor(tree$edge[, 1], levels = seq_len(ntip + tree$Nnode)))
  lab  <- function (v) if (v <= ntip) tree$tip.label[v] else if (is.null(tree$node.label)) '' else tree$node.label[v - ntip]
  rec  <- function (v) {
    e <- kids[[v]]
    if (!length(e)) return (lab(v))
    paste0('(', paste0(vapply(e, function (i) paste0(rec(tree$edge[i, 2]),
      if (!is.null(tree$edge.length)) paste0(':', fmt(tree$edge.length[i])) else ''), ''),
      collapse = ','), ')', lab(v))
  }
  paste0(rec(setdiff(tree$edge[, 1], tree$edge[, 2])), ';')
}

# The number of branches from the root down to the MRCA of `tips`.
stem_branches <- function (tree, tips) {
  ntip <- length(tree$tip.label)
  root <- ntip + 1L
  m    <- getMRCA(tree, tips)
  par  <- integer(ntip + tree$Nnode); par[tree$edge[, 2]] <- tree$edge[, 1]
  k <- 0L
  while (m != root) { m <- par[m]; k <- k + 1L }
  k
}

# Read as mieco's read_tree() reads, and as ape numbers it.
rt <- function (nwk) read.tree(text = nwk)


# ---- Input trees ----------------------------------------------------------

set.seed(2026)

# A random tree of n tips t1 .. tn with nodes n1, n2, ...: rtree(), its
# shortest internal branches below the root collapsed into multifurcations
# when `poly`,
# unrooted (a basal trichotomy) when `rooted = FALSE`.
rand_tree <- function (n, rooted = TRUE, poly = FALSE, labels = TRUE) {
  tr <- rtree(n, rooted = rooted, tip.label = paste0('t', seq_len(n)))
  if (poly) {
    # Multifurcations below the root, which keeps its two children.
    at_root <- tr$edge[, 1] == n + 1L
    tr$edge.length[at_root] <- tr$edge.length[at_root] + 1
    tr <- di2multi(tr, tol = stats::quantile(tr$edge.length, 0.3))
  }
  if (labels) tr$node.label <- paste0('n', seq_len(tr$Nnode))
  rt(to_newick(tr))
}

trees <- c(
  doc        = '((A:1,B:1)ab:1,(C:2,(D:1,E:3)de:1)cde:5)root;',
  intro      = '((A:1,B:1):1,C:5);',
  ex_tree    = to_newick(mieco::ex_tree),
  phylocom   = to_newick(local({ data(phylocom); phylocom$phylo })),
  unrooted   = '((a:1,b:1)x:1,(c:1,d:2)y:1,e:1)r;',
  polytomy   = '((a:1,b:2,c:3,d:1)x:2,(e:1,f:1,g:5)y:1,h:2)r;',
  no_lengths = '((a,b)x,(c,(d,e)y)z,f)r;',
  zero_len   = '((a:0,b:1)x:0,(c:1,(d:0,e:0)y:2)z:0)r;',
  one_child  = '((a:1,(b:2)p:1)x:1,c:3,d:2)r;',
  one_child_root = '(((a:1,b:3)x:1,(e:2,f:1)y:2)c:1)o;',
  rand60     = to_newick(rand_tree(60)),
  rand60_unrooted = to_newick(rand_tree(60, rooted = FALSE)),
  rand300_poly    = to_newick(rand_tree(300, poly = TRUE)),
  rand200_nolab   = to_newick(rand_tree(200, labels = FALSE)) )


# ---- ape's pruned trees -----------------------------------------------------

# Subsets of each tree's tips: all, one, two, random ones of several sizes,
# and every tip of one clade (the stem then matters).
subsets <- function (tr) {
  tips <- tr$tip.label
  n    <- length(tips)
  out  <- list(all = tips, one = sample(tips, 1L), two = sample(tips, 2L))
  for (f in c(0.1, 0.5, 0.9)) {
    k <- max(2L, round(f * n))
    if (k < n) out[[paste0('frac', f)]] <- sample(tips, k)
  }
  # The tips of a random clade of at least two tips below the root.
  nodes <- setdiff(unique(tr$edge[, 1]), n + 1L)
  if (length(nodes)) {
    cl <- extract.clade(tr, nodes[sample.int(length(nodes), 1L)])$tip.label
    out$clade <- cl
    if (length(cl) > 2L) out$clade_part <- sample(cl, length(cl) - 1L)
  }
  out
}

cases <- list()
for (nm in names(trees)) {
  tr <- rt(trees[[nm]])
  ss <- subsets(tr)
  for (sn in names(ss)) {
    tips <- ss[[sn]]
    ref  <- keep.tip(tr, tips)
    if (length(tips) > 1L && has.singles(ref)) ref <- collapse.singles(ref)
    case <- list(tree = nm, tips = tips, mrca = canon(ref))
    # With the stem, where ape can say: more than one tip, and lengths.
    if (length(tips) > 1L && !is.null(tr$edge.length)) {
      k <- stem_branches(tr, tips)
      kr <- if (k > 0L) keep.tip(tr, tips, root.edge = k) else ref
      # A root that already had one child: its branch joins the stem.
      if (has.singles(kr)) kr <- collapse.singles(kr, root.edge = TRUE)
      case$keep      <- canon(kr)
      case$root_edge <- if (is.null(kr$root.edge)) 0 else kr$root.edge
    }
    cases[[paste0(nm, '/', sn)]] <- case
  }
}


# ---- Diversity on pruned trees -----------------------------------------------

# For a table and the full tree: picante's pd() and mpd() on keep.tip()'s
# tree; phyloseq's UniFrac() (which prunes the tree itself) when `unifrac`.
downstream <- function (counts, tree, unifrac = TRUE) {
  pruned <- keep.tip(tree, colnames(counts))
  dis    <- cophenetic(pruned)
  out <- list(
    counts = counts, tree = to_newick(tree),
    pd     = setNames(picante::pd(counts, pruned)$PD, rownames(counts)),
    mpd    = setNames(picante::mpd(counts, dis), rownames(counts)),
    wmpd   = setNames(picante::mpd(counts, dis, abundance.weighted = TRUE), rownames(counts)) )
  if (unifrac) {
    ps <- phyloseq::phyloseq(
      phyloseq::otu_table(counts, taxa_are_rows = FALSE),
      phyloseq::phy_tree(tree) )
    stopifnot(phyloseq::ntaxa(ps) == ncol(counts),
              length(phyloseq::phy_tree(ps)$tip.label) == ncol(counts))
    uf <- function (...) as.matrix(phyloseq::UniFrac(ps, ...))[rownames(counts), rownames(counts)]
    out$unweighted <- uf(weighted = FALSE)
    out$weighted   <- uf(weighted = TRUE, normalized = FALSE)
    out$normalized <- uf(weighted = TRUE, normalized = TRUE)
  }
  out
}

# Random counts of n samples over `tips`, every sample non-empty.
rand_counts <- function (n, tips, p = 0.4) {
  repeat {
    x <- matrix(rpois(n * length(tips), 4) * rbinom(n * length(tips), 1, p),
                n, length(tips), dimnames = list(paste0('S', seq_len(n)), tips))
    if (all(rowSums(x) > 0)) return (x)
  }
}

data(phylocom)
r60   <- rt(trees[['rand60']])
r300  <- rt(trees[['rand300_poly']])
clade <- cases[['rand60/clade']]$tips

ds <- list(
  # picante's example: 25 of the tree's 32 tips are in the table.
  phylocom  = downstream(phylocom$sample, phylocom$phylo),
  # mieco's example data, three of its six features.
  ex_counts = downstream(mieco::ex_counts[, c('Streptococcus', 'Haemophilus', 'Staphylococcus')], mieco::ex_tree),
  # The introduction's tree, with only A and B present.
  intro     = downstream(matrix(c(1, 0, 0, 1), 2, dimnames = list(c('S1', 'S2'), c('A', 'B'))), rt(trees[['intro']])),
  # A random half of a random tree's tips, and one clade of it.
  rand60    = downstream(rand_counts(8, sample(r60$tip.label, 30)), r60),
  rand60_clade = downstream(rand_counts(6, clade), r60),
  # Multifurcations: picante only.
  rand300_poly = downstream(rand_counts(10, sample(r300$tip.label, 120)), r300, unifrac = FALSE) )


# ---- mieco against them (printed; needs mieco installed) -----------------------

if (requireNamespace('mieco', quietly = TRUE)) {

  cat('Pruned trees, mieco against ape (structure identical; largest relative length difference):\n')
  bad <- 0L
  for (key in names(cases)) {
    cs <- cases[[key]]
    tr <- mieco::read_tree(trees[[cs$tree]])
    m  <- canon(mieco::prune_tree(tr, cs$tips))
    same <- identical(m[, -6], cs$mrca[, -6])
    rd   <- max(c(0, abs(m$length - cs$mrca$length) / pmax(abs(cs$mrca$length), 1e-300)), na.rm = TRUE)
    if (!is.null(cs$keep)) {
      k <- canon(mieco::prune_tree(tr, cs$tips, root = 'keep'))
      if (k$n_nodes[1] == k$n_nodes[2] + 1L) {  # a root with one child
        stem <- k$length[2]
        k <- k[-1, ]; k$row <- k$row - 1L; k$parent <- pmax(k$parent - 1L, 0L); k$length[1] <- NA
        rownames(k) <- NULL
      } else stem <- 0
      same <- same && identical(k[, -6], cs$keep[, -6]) &&
        isTRUE(all.equal(stem, cs$root_edge, tolerance = 1e-14))
    }
    if (!same || rd > 1e-14) { bad <- bad + 1L; cat(sprintf('  %-28s DIFFERENT (%g)\n', key, rd)) }
  }
  cat(sprintf('  %d cases, %d different\n', length(cases), bad))

  cat('Diversity on pruned trees, mieco against picante and phyloseq (largest absolute difference):\n')
  for (nm in names(ds)) {
    d  <- ds[[nm]]
    tr <- mieco::prune_tree(mieco::read_tree(d$tree), d$counts)
    # NA (mpd of one species) must match NA.
    dif <- function (a, b) {
      a <- as.vector(unclass(a)); b <- as.vector(b)
      if (!identical(is.na(a), is.na(b))) return (Inf)
      max(c(0, abs(a - b)), na.rm = TRUE)
    }
    v  <- c(
      pd   = dif(mieco::faith(d$counts, tr), d$pd),
      mpd  = dif(mieco::mpd(d$counts, tr), d$mpd),
      wmpd = dif(mieco::weighted_mpd(d$counts, tr), d$wmpd) )
    if (!is.null(d$unweighted)) v <- c(v,
      unweighted = dif(as.matrix(mieco::unweighted_unifrac(d$counts, tr)), d$unweighted),
      weighted   = dif(as.matrix(mieco::weighted_unifrac(d$counts, tr)), d$weighted),
      normalized = dif(as.matrix(mieco::normalized_unifrac(d$counts, tr)), d$normalized) )
    cat(sprintf('  %-14s %s\n', nm, paste(names(v), signif(v, 3), sep = ' ', collapse = ', ')))
  }
}

out <- list(trees = trees, cases = cases, downstream = ds)
saveRDS(out, file.path('tests', 'full', 'expected', 'prune_tree.rds'), version = 2)
cat('wrote tests/full/expected/prune_tree.rds\n')
