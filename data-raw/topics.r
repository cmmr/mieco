# Writes the README's "What's Included" table and pkgdown's reference index
# from the topics registry (R/topics.r). Run from the package root after
# changing TOPICS, TOPIC_TASKS or TOPIC_SECTIONS, with the changed package
# installed; tests/full/{build,validation}/test-topics.r fails until the files match.

ns <- asNamespace('mieco')

# writeLines() to a file name writes CRLF on Windows; the repository is LF.
write_lf <- function (x, path) {
  con <- file(path, 'wb')
  on.exit(close(con))
  writeLines(x, con, useBytes = TRUE)
}

readme <- readLines('README.md', encoding = 'UTF-8')
start  <- grep('<!-- topics:start', readme, fixed = TRUE)
end    <- grep('<!-- topics:end', readme, fixed = TRUE)
stopifnot(length(start) == 1L, length(end) == 1L, start < end)
readme <- c(readme[seq_len(start)], ns$topics_readme_table(), readme[end:length(readme)])
write_lf(readme, 'README.md')

yml <- readLines('pkgdown/_pkgdown.yml', encoding = 'UTF-8')
ref <- grep('^reference:', yml)
stopifnot(length(ref) == 1L, !any(grepl('^[a-z]', yml[-seq_len(ref)])))
write_lf(c(yml[seq_len(ref - 1L)], ns$topics_pkgdown()), 'pkgdown/_pkgdown.yml')
