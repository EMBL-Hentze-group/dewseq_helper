#' @export
#' @importFrom methods as is
#' @importFrom dplyr mutate select
#' @importFrom GenomicRanges findOverlaps makeGRangesFromDataFrame pintersect sort
#' @importFrom S4Vectors queryHits subjectHits
#' @importFrom IRanges width
#' @title region overlap
#' @description Find overlap between regions and structure annotation in bed file. The structure annotaion should be in bed6 format.
#' @param region A data.frame containing the regions to be analyzed. See \code{\link[DEWSeq]{extractRegions}}
#' @param bed structure annotations in bed6 format
#' @param seqname The column name in \code{region} that contains the sequence names (e.g. chromosome names). Default is "chromosome".
#' @param start The column name in \code{region} that contains the start positions of the regions. Default is "region_begin".
#' @param end The column name in \code{region} that contains the end positions of the regions. Default is "region_end".
#' @param strand The column name in \code{region} that contains the strand information of the regions. Default is "strand".
#' @param starts_are_0based A logical value indicating whether the start positions in \code{region} are 0-based (TRUE) or 1-based (FALSE). Default is TRUE.
#' @param column_prefix A character string to prefix the new columns added to the output data.frame. Default is "motif".
#' @return A data.frame with the same columns as \code{region} plus the following new columns:
#' \itemize{
#'   \item <<column_prefix>>_start: start position of the structure within the region
#'   \item <<column_prefix>>_end: end position of the structure within the region
#'   \item <<column_prefix>>_span: The length of the structure that is covered within the region.
#'   \item <<column_prefix>>_fraction: The fraction of the structure that is covered within the region. For example, if a structure has a span of 100bp and the overlap with the region is 20bp, then the fraction is 0.2. }
structure_overlap <- function(
  region,
  bed,
  seqname = "chromosome",
  start = "region_begin",
  end = "region_end",
  strand = "strand",
  starts_are_0based = TRUE,
  column_prefix = "bed_overlap"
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
    seqnames.field = seqname,
    start.field = start,
    end.field = end,
    strand.field = strand,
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
  # Add new columns to region_gr
  region_gr$hit_start <- 0
  region_gr$hit_end <- 0
  region_gr$hit_span <- 0
  region_gr$hit_fraction <- 0.0
  region_idx <- subjectHits(overlaps)
  region_gr$hit_start[region_idx] <- start(intersect_gr)
  region_gr$hit_end[region_idx] <- end(intersect_gr)
  region_gr$hit_span[region_idx] <- width(intersect_gr)
  region_gr$hit_fraction[region_idx] <-
    width(intersect_gr) / width(bed_gr[queryHits(overlaps)])
  # Prepare output data.frame
  all_hits <- sort(region_gr) |>
    as.data.frame() |>
    select(-width)
  colnames(all_hits) <- c(
    colnames(region),
    paste0(column_prefix, "_start"),
    paste0(column_prefix, "_end"),
    paste0(column_prefix, "_span"),
    paste0(column_prefix, "_fraction")
  )
  return(all_hits)
}

#' @export
#' @importFrom methods as is
#' @importFrom dplyr if_else mutate
#' @importFrom GenomicRanges makeGRangesFromDataFrame findOverlaps pintersect distanceToNearest sort
#' @importFrom S4Vectors queryHits subjectHits mcols
#' @importFrom IRanges width
#' @importFrom BiocGenerics start end strand
#' @title motif distance
#' @description Find overlap between regions and motifs in bed file, and  for regions without motif overlap, compute the distance to the nearest motif. The motif bed file MUST be in bed6 format.
#' @param region A data.frame containing the regions to be analyzed. See \code{\link[DEWSeq]{extractRegions}}
#' @param bed motif annotations in bed6 format
#' @param seqname The column name in \code{region} that contains the sequence names (e.g. chromosome names). Default is "chromosome".
#' @param start The column name in \code{region} that contains the start positions of the regions. Default is "region_begin".
#' @param end The column name in \code{region} that contains the end positions of the regions. Default is "region_end".
#' @param strand The column name in \code{region} that contains the strand information of the regions. Default is "strand".
#' @param name The column name in \code{region} that contains the unique identifier for each region. Default is "regionStartId".
#' @param starts_are_0based A logical value indicating whether the start positions in \code{region} are 0-based (TRUE) or 1-based (FALSE). Default is TRUE.
#' @param column_prefix A character string to prefix the new columns added to the output data.frame. Default is "motif".
#' @return A data.frame with the same columns as \code{region} plus the following new columns:
#' \itemize{
#'   \item <<column_prefix>>_count: The number of motifs overlapping with each region.
#'   \item <<column_prefix>>_span: The total span of the overlapping motifs within each region.
#'   \item <<column_prefix>>_fraction: The fraction of the region that is covered by the overlapping motifs.
#'   \item distance_to_nearest_<<column_prefix>>: The distance from each region to the nearest motif. For regions that overlap with motifs, this value is set to 0. For regions that do not overlap with any motifs, this value is the distance to the nearest motif, with a negative sign if the nearest motif is upstream of the region (relative to strand).}
motif_distance <- function(
  region,
  bed,
  seqname = "chromosome",
  start = "region_begin",
  end = "region_end",
  strand = "strand",
  name = "regionStartId",
  starts_are_0based = TRUE,
  column_prefix = "motif"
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
    seqnames.field = seqname,
    start.field = start,
    end.field = end,
    strand.field = strand,
    starts.in.df.are.0based = starts_are_0based,
    keep.extra.columns = TRUE,
    ignore.strand = FALSE
  )
  names(region_gr) <- region[[name]]
  ## find overlaps first
  ov <- findOverlaps(region_gr, bed_gr, ignore.strand = FALSE)
  # new columns
  region_gr$motif_count <- tabulate(
    queryHits(ov),
    nbins = length(region_gr)
  )
  region_gr$motif_span <- 0
  region_gr$motif_fraction <- 0.0
  if (length(ov) > 0) {
    motif_spans <- pintersect(
      region_gr[queryHits(ov)],
      bed_gr[subjectHits(ov)]
    ) |>
      width() |>
      tapply(queryHits(ov), sum, default = 0)
    motif_fraction <- motif_spans /
      width(bed_gr[subjectHits(ov)]) |>
        tapply(queryHits(ov), sum, default = 0)
    motif_index <- as.numeric(names(motif_spans))
    region_gr$motif_span[motif_index] <- motif_spans
    region_gr$motif_fraction[motif_index] <- motif_fraction
  }
  # compute distance to nearest motif for each region without motif
  no_motif_gr <- region_gr[-queryHits(ov), ]
  dist_hits <- distanceToNearest(no_motif_gr, bed_gr, ignore.strand = FALSE)
  region_idx <- queryHits(dist_hits)
  motif_idx <- subjectHits(dist_hits)
  dist_df <- data.frame(
    strand = as.character(strand(no_motif_gr[region_idx])),
    r_start = start(no_motif_gr[region_idx]),
    r_end = end(no_motif_gr[region_idx]),
    m_start = start(bed_gr[motif_idx]),
    m_end = end(bed_gr[motif_idx]),
    dist = mcols(dist_hits)$distance
  ) |>
    mutate(
      dist_orient = if_else(
        ((strand == "+") & (m_end < r_start)) |
          ((strand == "-") & (m_start > r_end)),
        -dist,
        dist
      )
    )
  region_gr$nearest_motif_distance <- NA
  region_gr$nearest_motif_distance[queryHits(ov)] <- 0
  no_motif_gr$nearest_motif_distance <- NA
  no_motif_gr$nearest_motif_distance[queryHits(
    dist_hits
  )] <- dist_df$dist_orient
  # Combine results
  prev_hits <- setdiff(names(region_gr), names(no_motif_gr))
  region_gr <- c(region_gr[prev_hits], no_motif_gr) |> sort()
  names(region_gr) <- NULL
  region_df <- as.data.frame(region_gr) |>
    select(-width)
  colnames(region_df) <- c(
    colnames(region),
    paste0(column_prefix, "_count"),
    paste0(column_prefix, "_span"),
    paste0(column_prefix, "_fraction"),
    paste0("distance_to_nearest_", column_prefix)
  )
  region_df
}
