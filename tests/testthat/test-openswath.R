test_that("OpenSWATH imports use the matrix by default and preserve fraction rows", {
    path <- make_test_vault()
    sql <- c(
        "UPDATE quant_methods SET name='OpenSWATH' WHERE method_id=1",
        "UPDATE grouping_methods SET name='OpenSWATH' WHERE method_id=1",
        "UPDATE source_files SET format='openswath_pg_matrix' WHERE source_id=101",
        "UPDATE source_files SET format='openswath_pr_matrix' WHERE source_id=102",
        "UPDATE source_files SET format='openswath_report' WHERE source_id=103",
        "UPDATE peptidoforms SET notation='OpenSWATH'",
        "UPDATE precursor_quant SET fraction_id='F01'",
        "UPDATE precursors SET precursor_id=9007199254740993 WHERE precursor_id=51",
        "UPDATE precursor_quant SET precursor_id=9007199254740993 WHERE precursor_id=51",
        paste(
            "INSERT INTO protein_groups (group_id,source_id,source_group_id,method_id,group_type)",
            "VALUES (95,102,'P1;P2',1,'quantification')"
        ),
        "INSERT INTO protein_group_members VALUES (95,61),(95,62)",
        "INSERT INTO precursor_groups VALUES (9007199254740993,95)",
        paste(
            "INSERT INTO precursor_quant",
            "(quant_id,precursor_id,channel_id,source_id,method_id,quantity,fraction_id) VALUES",
            "(6,9007199254740993,111,102,1,30,'F02'),",
            "(7,9007199254740993,112,102,1,40,'F02'),",
            "(8,9007199254740993,111,103,2,15,'F02')"
        )
    )
    for (statement in sql) edit_test_vault(path, statement)
    vault <- open_vault(path)
    on.exit(close_vault(vault))

    expect_equal(unique(dplyr::collect(tbl_protein_quant(vault))$quantification_method), "OpenSWATH")
    expect_setequal(dplyr::collect(tbl_precursor_quant(vault))$fraction_id, c("F01", "F02"))

    ids <- c("9007199254740993|F01", "9007199254740993|F02")
    abundance <- matrix_precursor_abundance(vault, samples = c("S2", "S1"), duplicates = "error")
    expect_equal(abundance[ids, , drop = FALSE],
        matrix(c(NA_real_, 40, 10, 30), nrow = 2L, dimnames = list(ids, c("S2", "S1"))))

    reported <- matrix_precursor_abundance(vault, method = "Precursor.Quantity", duplicates = "error")
    expect_equal(unname(reported[ids, "S1"]), c(5, 15))

    se <- as_summarized_experiment(vault, level = "precursor")
    rows <- SummarizedExperiment::rowData(se)[ids, ]
    expect_equal(rows$precursor_id, rep("9007199254740993", 2L))
    expect_equal(rows$fraction_id, c("F01", "F02"))
    expect_equal(rows$leading_protein_accession, c("P1", "P1"))
    expect_equal(unname(SummarizedExperiment::assay(se)[ids, "S1"]), c(10, 30))

    peptide <- as_summarized_experiment(vault, level = "peptide", peptide_aggregation = "sum")
    expect_equal(SummarizedExperiment::rowData(peptide)[c("31|F01", "31|F02"), ]$fraction_id,
        c("F01", "F02"))
    expect_equal(unname(SummarizedExperiment::assay(peptide)[c("31|F01", "31|F02"), "S1"]), c(10, 30))
})
