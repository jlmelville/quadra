required_version <- "3.4.0"
version <- as.character(utils::packageVersion("lintr"))
if (version != required_version) {
  stop("Expected lintr ", required_version, ", found ", version, call. = FALSE)
}
message("Linting with lintr ", version)

# Load the checkout and test helpers so lintr can resolve cross-file references.
pkgload::load_all(helpers = TRUE, quiet = TRUE)
lints <- lintr::lint_package()
print(lints)
quit(status = if (length(lints) > 0L) 1L else 0L)
