#' @export
#' @imprtFrom methods as is
#' @importFrom dplyr mutate
#' @importFrom dplyr select
#' @importFrom GenomicRanges findOverlaps
#' @importFrom GenomicRanges makeGRangesFromDataFrame
#' @importFrom GenomicRanges pintersect
#' @importFrom IRanges width
#' @title region overlap
#' @description Find overlaps between a region and a bed file. The bed file MUST be stranded, should have at least 6 columns: chrom, start, end, name, score, strand.
region_overlap <- function(
  region,
  bed,
  region_seqname = "chromosome",
  region_start = "region_begin",
  region_end = "region_end",
  region_strand = "strand",
  starts_are_0based = TRUE,
  colum_prefix = "bed_overlap"
) {
  if (dim(bed)[2] < 6) {
    stop(
      "bed MUST be stranded, should have at least 6 columns: chrom, start, end, name, score, strand"
    )
  }
  bed <- bed[, 1:6]
  colnames(bed) <- c("chrom", "start", "end", "name", "score", "strand")
  bed_gr <- makeGRangesFromDataFrame(
    df = bed,
    seqnames.field = "chrom",
    start.field = "start",
    end.field = "end",
    strand.field = "strand",
    starts.in.df.are.0based = TRUE,
    keep.extra.columns = FALSE,
    ignore.strand = FALSE
  )
  region_gr <- makeGRangesFromDataFrame(
    df = region,
    seqnames.field = region_seqname,
    start.field = region_start,
    end.field = region_end,
    strand.field = region_strand,
    starts.in.df.are.0based = starts_are_0based,
    keep.extra.columns = TRUE,
    ignore.strand = FALSE
  )
  overlaps <- findOverlaps(bed_gr, region_gr, ignore.strand = FALSE)
  if (length(overlaps) == 0) {
    warning("No overlaps found between region_gr and bed_gr.")
    return(region)
  }
  intersect_gr <- pintersect(
    bed_gr[queryHits(overlaps)],
    region_gr[subjectHits(overlaps)]
  )
  # Prepare output data.frame
  hits <- region_gr[subjectHits(overlaps), ] |>
    as.data.frame() |>
    select(-width) |>
    mutate(
      hit_start = start(intersect_gr),
      hit_end = end(intersect_gr),
      hit_span = width(intersect_gr),
      hit_fraction = hit_span / width(bed_gr[queryHits(overlaps)])
    )
  no_hits <- region_gr[-unique(subjectHits(overlaps)), ] |>
    as.data.frame() |>
    select(-width) |>
    mutate(
      hit_start = 0,
      hit_end = 0,
      hit_span = 0,
      hit_fraction = 0.0
    )
  all_hits <- rbind(hits, no_hits)
  colnames(all_hits) <- c(
    colnames(region),
    paste0(colum_prefix, "_start"),
    paste0(colum_prefix, "_end"),
    paste0(colum_prefix, "_span"),
    paste0(colum_prefix, "_fraction")
  )
  return(all_hits)
}
