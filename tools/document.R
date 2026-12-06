args <- commandArgs(TRUE)
pkg <- if (length(args)) normalizePath(args[1]) else
    normalizePath('.')
roxygen2::roxygenise(pkg, roclets = c('rd', 'namespace'),
    load_code = function(path) {
        env <- new.env(parent = globalenv())
        methods::setPackageName('.GlobalEnv', env)
        deps <- desc::desc_get_deps(path)
        for (name in deps$package[deps$type %in% c('Depends', 'Imports') &
            deps$package != 'R']) {
            suppressPackageStartupMessages(require(name, character.only = TRUE))
        }
        for (file in list.files(file.path(path, 'R'), pattern = '\\.[Rr]$',
            full.names = TRUE)) {
            sys.source(file, envir = env, keep.source = TRUE)
        }
        env
    })
