test_mold_Seqinfo <- function() {
    si <- Seqinfo::Seqinfo(c("chr2", "chr1"), c(100L, 200L),
                          isCircular = c(FALSE, TRUE), genome = "test")
    df <- mold(si)
    checkEquals(anyDuplicated(names(df)), 0L)
    checkEquals(as.character(df$seqnames), Seqinfo::seqnames(si))
    checkEquals(unname(df$seqlengths), unname(Seqinfo::seqlengths(si)))
    checkEquals(unname(df$isCircular), unname(Seqinfo::isCircular(si)))
    checkEquals(unname(df$genome), unname(Seqinfo::genome(si)))
}

test_mold_Rle <- function() {
    x <- S4Vectors::Rle(c(1L, 1L, 2L))
    df <- mold(x)
    checkEquals(names(df), c("value", "x", "y", "row", "col"))
    checkEquals(df$value, c(1L, 1L, 2L))
    checkEquals(df$x, c(1, 2, 3))
}
