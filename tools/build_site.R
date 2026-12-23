# Run from the repository root with this version of autoGTF installed.
# Rscript --vanilla tools/build_site.R
pkg <- "autoGTF"
stopifnot(file.exists(file.path(pkg, "DESCRIPTION")),
          requireNamespace(pkg, quietly = TRUE),
          packageVersion(pkg) == read.dcf(file.path(pkg, "DESCRIPTION"))[1, "Version"])
options(width = 82, repos = c(CRAN = "https://cloud.r-project.org"))
if (!"--finish-only" %in% commandArgs(TRUE)) {
    pkgdown::build_site(pkg, preview = FALSE, install = FALSE, new_process = FALSE,
                        examples = TRUE)
}
stopifnot(file.exists("docs/index.html"), file.exists("docs/articles/validation.html"))
if (!file.exists("docs/.nojekyll")) stopifnot(file.create("docs/.nojekyll"))

# Preserve links to former S3 method names within the new site.
ref <- file.path("docs", "reference")
former <- c("predict.bestrankGTF.html",
            "print.bestrankGTF.html",
            "summary.bestrankGTF.html")
for (name in former) {
    dest <- sub("bestrankGTF", pkg, name, fixed = TRUE)
    stopifnot(file.exists(file.path(ref, dest)))
    h <- sprintf(paste0('<!doctype html><html lang="en"><head><meta charset="utf-8">',
        '<title>Moved to %1$s</title><link rel="canonical" href="%1$s">',
        '<meta http-equiv="refresh" content="0;url=%1$s"></head>',
        '<body><p>See <a href="%1$s">%1$s</a>.</p></body></html>'), dest)
    writeLines(h, file.path(ref, name), useBytes = TRUE)
}

# pkgdown can leave lines of indentation between HTML blocks.
for (page in list.files("docs/articles", pattern = "\\.html$", full.names = TRUE)) {
    html <- readLines(page, encoding = "UTF-8", warn = FALSE)
    blank <- grepl("^[ \t]+$", html)
    if (any(blank)) {
        html[blank] <- ""
        writeBin(charToRaw(paste0(paste(enc2utf8(html), collapse = "\n"), "\n")), page)
    }
}
