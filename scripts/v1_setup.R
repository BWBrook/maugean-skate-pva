# Shared setup for independently executable V1 studies and checks.
v1_modules <- c("parameters", "diagnostics", "environment_tapes", "harbour_physics",
                 "model_seasonal", "historical_v1", "v1_telemetry", "v1_observation",
                 "v1_library", "v1_fit", "v1_profile_bounds", "v1_audit", "v1_diagnostics", "v1_protocol",
                 "v1_marginal", "v1_baselines", "v1_hindcast", "v1_targets", "v1_sensitivity",
                 "v1_reporting")
for (module in v1_modules) {
  source(paste0("R/", module, ".R"))
}
v1_context <- function() {
  if (!identical(as.character(utils::packageVersion("OpenPVA")), "2.4.0")) {
    stop("This study requires the public OpenPVA v2.4.0 release")
  }
  .build_v1_static_context(load_skate_parameters(), load_v1_monthly_forcing())
}
v1_workers <- function(args) {
  w <- grep("^--workers=", args, value = TRUE)
  if (!length(w)) return(1L)
  n <- as.integer(sub("^--workers=", "", w))
  stopifnot(length(n) == 1L, is.finite(n), n >= 1L)
  n
}

# Secondary build check against the tagged source installation used here.
# Hash deparsed function signatures and bodies. R versions may render
# expressions differently, so report the version with the fingerprint.
v1_engine_fingerprint <- function() {
  ns <- asNamespace("OpenPVA")
  names <- sort(ls(ns, all.names = TRUE),method="radix")
  functions <- lapply(names, get, envir=ns, inherits=FALSE)
  keep <- vapply(functions,function(x) is.function(x) && identical(environment(x),ns), logical(1))
  contents <- unlist(Map(function(x,key) c(key,deparse(formals(x)),deparse(body(x))),
                         functions[keep],names[keep]),use.names=FALSE)
  path <- tempfile()
  on.exit(unlink(path))
  writeBin(charToRaw(paste0(paste(enc2utf8(contents),collapse="\n"),"\n")),path)
  c(count=as.character(sum(keep)), sha256=unname(tools::sha256sum(path)))
}
