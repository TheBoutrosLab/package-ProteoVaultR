# Prepare a local copy of the published demo database for the documentation.
# Run from the repository root with the source file and output directory.
prepare_demo_schema <- function(source, directory) {
    dir.create(directory, recursive = TRUE, showWarnings = FALSE)
    destination <- file.path(directory, basename(source))
    if (file.exists(destination)) stop("Demo destination already exists: ", destination)
    temporary <- tempfile(tmpdir = directory, fileext = ".duckdb")
    on.exit(unlink(temporary))
    if (!file.copy(source, temporary)) stop("Could not copy demo database: ", source)

    connection <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE), dbdir = temporary)
    tryCatch({
        version <- DBI::dbGetQuery(connection,
            "SELECT value FROM metadata WHERE key = 'schema_version'")$value
        if (identical(version, "1.1.0")) {
            schema <- paste(readLines("tests/testthat/fixtures/schema-v1.sql"), collapse = "\n")
            statements <- trimws(strsplit(schema, ";", fixed = TRUE)[[1L]])
            views <- grep("^CREATE VIEW precursor_quant_(readable|long) AS", statements, value = TRUE)
            stopifnot(length(views) == 2L)
            DBI::dbWithTransaction(connection, {
                DBI::dbExecute(connection, "ALTER TABLE precursor_quant ADD COLUMN fraction_id VARCHAR")
                for (view in views) {
                    DBI::dbExecute(connection, sub("^CREATE VIEW", "CREATE OR REPLACE VIEW", view))
                }
                DBI::dbExecute(connection, "UPDATE metadata SET value = '1.2.0' WHERE key = 'schema_version'")
            })
        } else if (!identical(version, "1.2.0")) {
            stop("Unexpected demo schema version: ", paste(version, collapse = ", "))
        }
    }, finally = DBI::dbDisconnect(connection))

    if (!file.rename(temporary, destination)) stop("Could not publish demo copy: ", destination)
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript .github/scripts/prepare-demo-schema.R SOURCE OUTPUT_DIR")
prepare_demo_schema(args[[1L]], args[[2L]])
