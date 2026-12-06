# Verify documentation without modifying the source tree ----------
check_documentation <- function(pkg) {
    staging <- tempfile('sfaR-documentation-')
    dir.create(staging)
    on.exit(unlink(staging, recursive = TRUE))
    for (name in c('R', 'man', 'DESCRIPTION', 'NAMESPACE')) {
        stopifnot(file.copy(file.path(pkg, name), staging, recursive = TRUE))
    }
    status <- system2(file.path(R.home('bin'), 'Rscript'),
        c(shQuote(file.path(pkg, 'tools/document.R')), shQuote(staging)))
    stopifnot(status == 0L)
    old_pages <- list.files(file.path(pkg, 'man'))
    new_pages <- list.files(file.path(staging, 'man'))
    stopifnot(identical(old_pages, new_pages))
    paths <- c('NAMESPACE', file.path('man', old_pages))
    old <- tools::md5sum(file.path(pkg, paths))
    new <- tools::md5sum(file.path(staging, paths))
    if (anyNA(old) || any(old != new)) {
        stop('Documentation differs from its roxygen source.', call. = FALSE)
    }
    cat('Documentation and NAMESPACE match their roxygen source.\n')
}
args <- commandArgs(TRUE)
check_documentation(normalizePath(if (length(args)) args[1L] else '.'))
