# q2-mieco

[mieco](https://github.com/cmmr/mieco)'s functions as actions of
[QIIME 2](https://qiime2.org): diversity, distances, ordination, tests of distances and of
diversity, differential abundance, longitudinal analyses.

```
conda activate <a QIIME 2 environment>
pip install git+https://github.com/cmmr/mieco
pip install --no-deps "git+https://github.com/cmmr/mieco#subdirectory=q2"
qiime dev refresh-cache
qiime mieco --help
```

```
qiime mieco beta-div  --i-table table.qza --p-metric bray --o-distance-matrix bray.qza
qiime mieco pcoa      --i-dm bray.qza --o-ordination pcoa.qza
qiime mieco permanova --i-dm bray.qza --m-metadata-file metadata.tsv --p-formula "~ diet * day" --p-by terms \
                      --o-visualization permanova.qzv
qiime mieco ancombc   --i-table table.qza --m-metadata-file metadata.tsv --p-formula "~ diet + ph" --o-differentials da.qza
qiime metadata tabulate --m-input-file da.qza --o-visualization da.qzv
qiime mieco plot-composition --i-table table.qza --i-taxonomy taxonomy.qza --m-metadata-file metadata.tsv \
                      --p-groups diet --p-feature-groups Phylum --o-visualization composition.qzv
```

- An action has the name and the parameters of the function in R and Python, and gives the same
  numbers. `data` is `metadata` here, and `cpus` is `threads`, 1 by default as in QIIME 2.
- **What goes in:** `FeatureTable[Frequency]` (and `RelativeFrequency` where a method takes proportions), which is
  not made dense on the way; `DistanceMatrix`; `SampleData[AlphaDiversity]`; `Phylogeny[Rooted]`; metadata;
  for the figures of a table, `FeatureData[Taxonomy]`, whose ranks go by name (`--p-feature-groups Phylum`).
- **What comes out:** `SampleData[AlphaDiversity]`, `DistanceMatrix`, `PCoAResults` (of ordinations without
  eigenvalues, these are 0), a feature table, or, of differential abundance, `FeatureData[MiecoDifferential]`
  (below). Any other result is a visualization: a page with its tables, as text to
  download too, the figure where mieco's library draws one, and `result.moxi`, the whole of it for R, Python and the
  command line.
- **Figures of a table:** `plot-composition`, `plot-abundance`, `plot-ternary`, `plot-frequency` and `coda-dendrogram` are
  visualizers. The page has the figure, to download as SVG, PDF or PNG, and the table that is drawn.
- **Differential abundance has a type of its own**, `FeatureData[MiecoDifferential]`, since QIIME 2's
  `FeatureData[Differential]` takes numbers alone. It keeps every column, text included (what is compared, why a
  feature has no test), the result's other tables and its settings: `qiime tools export` gives
  `differentials.tsv`, the table, and `result.moxi`, the whole result for R, Python and the command line. Where QIIME 2
  takes metadata of features it can be given as it is (`metadata tabulate`, `feature-table filter-features --m-metadata-file da.qza
  --p-where "[dietfibre: reject]='true'"`): a row per feature, a column for each covariate and column.
  `qiime mieco to-differential` makes a `FeatureData[Differential]` of it, for actions that take
  only that. What it loses: the columns of text, the other tables and the settings; true and false become 1 and 0.
- The actions are made from mieco's own description of its functions when the plugin is loaded.
  Those whose arguments or results have no type in QIIME 2 are left out:
  `python -c "from q2_mieco._actions import left_out; print(left_out())"` says which and why.
- Descriptions say which plugin's method an action follows, where mieco's was ported from one
  (q2-longitudinal, q2-feature-table, q2-sample-classifier, q2-boots, q2-perc-norm), and which QIIME 2 has too.
- A column of true and false is text in QIIME 2's metadata, so `decontam-not`, whose controls are such a
  column, can't be told them yet.

Tests: `pytest q2/tests` in a QIIME 2 environment, from mieco's repository. They run every action.
