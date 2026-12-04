# Build the separate TMB library from src/TMB.
# Hash local and shared dependencies so preserved timestamps cannot hide edits.
.sfa_tmb_build <- function(flags = "", compile = TMB::compile) {
  stem <- "sfaTMB"
  source <- paste0(stem, ".cpp")
  products <- c(paste0(stem, .Platform$dynlib.ext), paste0(stem, ".o"))
  stamp <- paste0(stem, "-build.rds")
  if (!file.exists(source)) {
    stop("Missing TMB objective: ", source, call. = FALSE)
  }
  dependencies <- c(
    list.files(
      ".",
      pattern = "\\.(cpp|hpp|h)$",
      full.names = TRUE,
      recursive = TRUE
    ),
    list.files(
      "../include",
      pattern = "\\.(hpp|h)$",
      full.names = TRUE,
      recursive = TRUE
    ),
    list.files(
      "../numerics",
      pattern = "\\.(hpp|h)$",
      full.names = TRUE,
      recursive = TRUE
    ),
    "compile.R"
  )
  dependencies <- sort(unique(dependencies))
  user_makevars <- Sys.getenv("R_MAKEVARS_USER", unset = NA_character_)
  if (is.na(user_makevars)) {
    user_makevars <- path.expand("~/.R/Makevars")
  }
  state <- list(
    dependencies = tools::md5sum(dependencies),
    flags = flags,
    R = R.version[c("platform", "major", "minor")],
    TMB = as.character(utils::packageVersion("TMB")),
    RcppEigen = as.character(utils::packageVersion("RcppEigen")),
    framework = getOption("tmb.ad.framework", "CppAD"),
    userMakevars = if (file.exists(user_makevars)) {
      unname(tools::md5sum(user_makevars))
    } else {
      NA_character_
    }
  )
  if (anyNA(state$dependencies)) {
    stop("Cannot read a TMB build dependency.", call. = FALSE)
  }
  previous <- if (file.exists(stamp)) {
    tryCatch(readRDS(stamp), error = function(e) NULL)
  } else {
    NULL
  }
  rebuild <- !all(file.exists(products)) || !identical(state, previous)
  if (rebuild) {
    unlink(c(products, stamp))
    status <- compile(
      file = source,
      PKG_CXXFLAGS = flags,
      CXX_STD = "CXX17",
      safebounds = FALSE,
      safeunload = FALSE
    )
    if (
      !is.numeric(status) ||
        length(status) != 1L ||
        is.na(status) ||
        status != 0 ||
        !all(file.exists(products))
    ) {
      stop("The TMB library was not built successfully.", call. = FALSE)
    }
    saveRDS(state, stamp)
  }
  target <- file.path("..", products[1L])
  if (
    !file.exists(target) ||
      !identical(
        unname(tools::md5sum(products[1L])),
        unname(tools::md5sum(target))
      )
  ) {
    if (!file.copy(products[1L], target, overwrite = TRUE)) {
      stop("Cannot copy the compiled TMB library to src.", call. = FALSE)
    }
  }
  invisible(rebuild)
}

# Sourcing this file exposes the build helper for focused dependency tests.
if (sys.nframe() == 0L) {
  .sfa_tmb_build(paste(commandArgs(trailingOnly = TRUE), collapse = " "))
}
