## Ported from rtracklayer/inst/unitTests/test_twoBit.R

test_2bit <- system.file("extdata", "test.2bit", package = "Bioc.2bit")

correct_name <- "gi|157704452|ref|AC_000143.1|"
correct_seq <- paste0(
    "TGATGGAAGAATTATTTGAAAGCCATATAGAATGAAATGACTCTATACCC",
    "AAATTAAAACTCAAAAACTTACTCAAAATAGTCCAGAGACTACAACTTCA"
)
correct_char <- setNames(correct_seq, correct_name)
correct_2bit <- DNAStringSet(correct_char)

test_that("import() works on a 2bit file", {
    expect_identical(import(test_2bit), correct_2bit)
    expect_identical(import(TwoBitFile(test_2bit)), correct_2bit)
    expect_identical(import.2bit(test_2bit), correct_2bit)
})

test_that("seqinfo() works on a TwoBitFile object", {
    si <- seqinfo(TwoBitFile(test_2bit))
    expect_identical(Seqinfo::seqlengths(si), setNames(100L, correct_name))
})

test_that("export() / import() round trip", {
    for (ext in c(".2bit", ".twoBit")) {
        out <- tempfile(fileext = ext)
        export(correct_2bit, out)
        expect_identical(import(out), correct_2bit)
        unlink(out)
    }

    out <- tempfile(fileext = ".2bit")
    on.exit(unlink(out))

    ## character vector
    export(correct_char, out)
    expect_identical(import(out), correct_2bit)

    ## export.2bit()
    export.2bit(correct_2bit, out)
    expect_identical(import(out), correct_2bit)

    ## multiple sequences, with Ns
    x <- DNAStringSet(c(a = "NNACGTN", b = "T", c = "ACGTNNNNACGTA"))
    export(x, out)
    expect_identical(import(out), x)

    ## no names
    export(unname(x), out)
    expect_identical(import(out), setNames(x, 1:3))
})

test_that("import() and getSeq() honor 'which'", {
    which_range <- IRanges(c(10, 40), c(30, 42))
    correct_which <- correct_2bit[[1]][which_range]
    which <- GenomicRanges::GRanges(names(correct_2bit), which_range)
    expect_identical(unlist(import(test_2bit, which = which)), correct_which)

    ## getSeq() with ranges on the minus strand
    rc_which <- GenomicRanges::GRanges(
        names(correct_2bit),
        which_range,
        strand = c("-", "+")
    )
    current <- getSeq(TwoBitFile(test_2bit), which = rc_which)
    target <- extractAt(correct_2bit[[1]], which_range)
    target[1] <- reverseComplement(target[1])
    expect_identical(as.character(current), as.character(target))

    ## empty 'which'
    which <- GenomicRanges::GRanges(character(), IRanges())
    expect_identical(
        as.character(import(test_2bit, which = which)),
        as.character(DNAStringSet())
    )

    ## 'which' with empty range
    which <- GenomicRanges::GRanges(names(correct_2bit), IRanges(1, 0))
    expect_identical(as.character(import(test_2bit, which = which)), "")

    ## unknown sequence
    which <- GenomicRanges::GRanges("foo", IRanges(1, 5))
    expect_error(import(test_2bit, which = which), "not in 2bit file")

    ## out-of-bounds ranges
    for (r in list(IRanges(90, 101), IRanges(0, 5), IRanges(-5, 5))) {
        which <- GenomicRanges::GRanges(names(correct_2bit), r)
        expect_error(import(test_2bit, which = which), "out of bounds")
    }
    which <- GenomicRanges::GRanges(names(correct_2bit), IRanges(1, 100))
    expect_identical(
        as.character(import(test_2bit, which = which)),
        correct_seq
    )
})

test_that("invalid input is rejected", {
    out <- tempfile(fileext = ".2bit")
    on.exit(unlink(out))
    expect_error(export(paste0(correct_char, "L"), out))
    expect_error(export(DNAStringSet("ACGR"), out), "ambiguity")
    expect_error(export(DNAStringSet(""), out), "Empty strings")
    long_name <- strrep("x", 256)
    expect_error(
        export(setNames(correct_2bit, long_name), out),
        "sequence name too long"
    )
    expect_error(TwoBitFile("http://example.com/x.2bit"), "local file paths")

    ## errors raised by the 2bit C library must not kill the R session
    writeLines("this is not a 2bit file", out)
    expect_error(import(out))
    expect_error(import(tempfile(fileext = ".2bit")))
})

test_that("export() to a TwoBitFile object accepts the documented formats", {
    out <- tempfile(fileext = ".2bit")
    on.exit(unlink(out))
    con <- TwoBitFile(out)

    export.2bit(correct_2bit, con)
    expect_identical(import(out), correct_2bit)
    export.2bit(correct_char, con)
    expect_identical(import(out), correct_2bit)
    for (format in c("2bit", "2BIT", "twoBit", "twobit")) {
        unlink(out)
        export(correct_2bit, con, format = format)
        expect_identical(import(out), correct_2bit)
    }
    expect_error(
        export(correct_2bit, con, format = "fasta"),
        "'format' must be"
    )
})

test_that("masks are written to the 2bit file", {
    skip_if_not_installed("Rtwobitlib")
    out <- tempfile(fileext = ".2bit")
    on.exit(unlink(out))

    x <- DNAString("ACGTNNGTACGT")
    masked <- x
    masks(masked) <- Mask(12, start = c(2, 9), end = c(3, 12))
    ## .DNAString_to_twoBit() and .TwoBits_export() are used by BSgenome
    twoBits <- list(
        Bioc.2bit:::.DNAString_to_twoBit(masked, "masked"),
        Bioc.2bit:::.DNAString_to_twoBit(x, "unmasked")
    )
    Bioc.2bit:::.TwoBits_export(twoBits, out)

    ## twobit_read() returns the masked regions in lower case
    expect_identical(
        Rtwobitlib::twobit_read(out),
        c(masked = "AcgTNNGTacgt", unmasked = "ACGTNNGTACGT")
    )
    ## import() still returns the full sequences
    expect_identical(
        as.character(import(out)),
        c(masked = "ACGTNNGTACGT", unmasked = "ACGTNNGTACGT")
    )
})

test_that("'twoBit' pointers cannot be used after they are freed", {
    skip_if_not_installed("Rtwobitlib")
    out <- tempfile(fileext = ".2bit")
    on.exit(unlink(out))
    twoBit <- Bioc.2bit:::.DNAString_to_twoBit(DNAString("ACGTNNGT"), "a")

    ## a failed write leaves the pointers usable
    bad_path <- file.path(tempfile(), "x.2bit")
    expect_error(Bioc.2bit:::.TwoBits_export(list(twoBit), bad_path))

    ## same pointer twice in the list (import() rejects duplicated names)
    Bioc.2bit:::.TwoBits_export(list(twoBit, twoBit), out)
    expect_identical(
        Rtwobitlib::twobit_read(out),
        c(a = "ACGTNNGT", a = "ACGTNNGT")
    )
    md5 <- tools::md5sum(out)

    ## a second write fails without touching the file
    expect_error(
        Bioc.2bit:::.TwoBits_export(list(twoBit), out),
        "no longer valid"
    )
    expect_identical(tools::md5sum(out), md5)
    rm(twoBit)
    expect_no_error(gc())
})
