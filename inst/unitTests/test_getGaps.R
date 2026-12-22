test_getGaps <- function() {
    gr <- GRanges("chr1", IRanges(c(1L, 11L), width = 5L),
                  strand = "+", stepping = c(1L, 1L), group = "a")
    gaps <- getGaps(gr, group.name = "group")
    checkEquals(length(gaps), 1L)
    checkEquals(colnames(mcols(gaps)), c("stepping", "group", "type"))
    checkEquals(gaps$stepping, 1L)
    checkEquals(gaps$group, "a")
    checkEquals(anyDuplicated(names(as.data.frame(gaps))), 0L)
}
