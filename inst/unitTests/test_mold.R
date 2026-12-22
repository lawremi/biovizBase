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
