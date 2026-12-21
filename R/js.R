the <- new.env(parent = emptyenv())

.onLoad <- function(libname, pkgname) {
  the$pid <- Sys.getpid()
}

# V8 hangs starting in a forked child, and a context copied into one is
# unusable, so a forked worker refuses rather than hanging
js_context <- function() {
  if (!identical(Sys.getpid(), the$pid)) {
    stop(
      "V8 hangs in a forked worker, such as parallel::mclapply()'s: ",
      "map in a socket cluster, such as parallel::makeCluster()'s",
      call. = FALSE
    )
  }
  if (is.null(the$ctx)) {
    the$ctx <- V8::v8()
    the$ctx$source(system.file("js", "ggprotein3d.js", package = "ggprotein3d"))
  }
  the$ctx
}

# Calls one bridge function with a list, which goes over as JSON, and returns
# its JSON answer parsed. A JavaScript error reaches R as its own message.
js_call <- function(fun, args) {
  arg <- jsonlite::toJSON(args, auto_unbox = TRUE, null = "null", digits = NA)
  out <- tryCatch(
    js_context()$call(paste0("ggprotein3d.", fun), arg),
    error = function(e) {
      stop(sub("^Error: ", "", conditionMessage(e)), call. = FALSE)
    }
  )
  jsonlite::fromJSON(out, simplifyVector = TRUE, simplifyDataFrame = FALSE)
}
