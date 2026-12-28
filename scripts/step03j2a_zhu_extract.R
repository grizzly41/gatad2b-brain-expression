suppressPackageStartupMessages(library(Matrix))

args <- commandArgs(trailingOnly = TRUE)

stopifnot(length(args) == 2L)

input <- args[1]
output <- args[2]

stopifnot(file.exists(input))
stopifnot(!file.exists(output))

panel <- c(
    "GATAD2B", "GATAD2A",
    "CHD3", "CHD4",
    "MBD2", "MBD3",
    "HDAC1", "HDAC2",
    "MTA1", "MTA2", "MTA3",
    "RBBP4", "RBBP7"
)

cat("=== R ENVIRONMENT ===\n")
cat(R.version.string, "\n")
cat("Matrix:", as.character(packageVersion("Matrix")), "\n")

cat("=== SOURCE MATRIX ===\n")

m <- readRDS(input)

stopifnot(inherits(m, "dgCMatrix"))
stopifnot(isTRUE(validObject(m)))
stopifnot(identical(dim(m), c(30201L, 45549L)))
stopifnot(length(m@x) == 85986944)
stopifnot(!is.null(rownames(m)))
stopifnot(!is.null(colnames(m)))
stopifnot(anyDuplicated(rownames(m)) == 0L)
stopifnot(anyDuplicated(colnames(m)) == 0L)
stopifnot(!anyNA(rownames(m)))
stopifnot(!anyNA(colnames(m)))
stopifnot(all(nzchar(rownames(m))))
stopifnot(all(nzchar(colnames(m))))
stopifnot(all(panel %in% rownames(m)))

cat("Dimensions:", dim(m), "\n")
cat("Stored entries:", length(m@x), "\n")

cat("=== FULL NUMERIC QC ===\n")

block <- 10000000L

for (start in seq.int(1L, length(m@x), by = block)) {
    end <- min(start + block - 1L, length(m@x))
    x <- m@x[start:end]

    stopifnot(all(is.finite(x)))
    stopifnot(all(x > 0))
    stopifnot(all(x == floor(x)))

    cat("SCAN:", end, "/", length(m@x), "\n")
}

stopifnot(max(m@x) == 828)

total <- Matrix::colSums(m)

stopifnot(all(total > 0))
stopifnot(sum(total) == 175761621)

counts <- t(as.matrix(m[panel, , drop = FALSE]))

stopifnot(sum(counts[, "GATAD2B"]) == 30748)
stopifnot(sum(counts[, "GATAD2B"] > 0) == 18103)
stopifnot(all(rowSums(counts) <= total))

out <- data.frame(
    Cell_ID = colnames(m),
    total_umi = total,
    counts,
    check.names = FALSE,
    stringsAsFactors = FALSE
)

cat("=== PANEL SUMMARY ===\n")

for (gene in panel) {
    cat(
        gene,
        "positive =", sum(counts[, gene] > 0),
        "total =", sum(counts[, gene]),
        "\n"
    )
}

write.table(
    out,
    file = output,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

cat("OUTPUT:", output, "\n")
cat("STEP03J2A_R_EXTRACTION_PASS\n")
