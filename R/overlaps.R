#' @export
#' @importFrom methods as is
#' @importFrom dplyr mutate select
#' @importFrom GenomicRanges findOverlaps makeGRangesFromDataFrame
#' @importFrom GenomicRanges pintersect sort
#' @importFrom S4Vectors queryHits subjectHits
#' @importFrom IRanges width
#' @title structure overlap
#' @description Find overlap between regions and structure annotation in bed
#'     file. The structure annotaion should be in bed6 format.
#' @param regions A data.frame containing the regions to be analyzed.
#'     See \code{\link[DEWSeq]{extractRegions}}
#' @param bed structure annotations in bed6 format
#' @param seqname The column name in \code{regions} that contains the
#'      sequence names (e.g. chromosome names). Default is \code{chromosome}.
#' @param start The column name in \code{regions} that contains the
#'      start positions of the regions. Default is \code{region_begin}.
#' @param end The column name in \code{regions} that contains the
#'      end positions of the regions. Default is \code{region_end}.
#' @param strand The column name in \code{regions} that contains the
#'      strand information of the regions. Default is \code{strand}.
#' @param startsAre0based A logical value indicating whether the
#'       start positions in \code{regions}: 0-based (TRUE) or 1-based (FALSE).
#'       Default is \code{TRUE}.
#' @param columnPrefix A character string to prefix the new columns added to the
#'       output data.frame. Default is \code{motif}.
#' @return A data.frame with the same columns as \code{regions} plus the
#'       following new columns:
#' \itemize{
#'   \item <<columnPrefix>>_start: start position of the
#'       structure within the region
#'   \item <<columnPrefix>>_end: end position of the structure within the region
#'   \item <<columnPrefix>>_span: The length of the structure that
#'       is covered within the region.
#'   \item <<columnPrefix>>_fraction: The fraction of the structure that is
#'       covered within the region. For example, if a structure
#'       is 100bp long and the overlap within the region is 20bp,
#'       then the fraction is 0.2. }
structureOverlap <- function(
  regions,
  bed,
  seqname = "chromosome",
  start = "region_begin",
  end = "region_end",
  strand = "strand",
  startsAre0based = TRUE,
  columnPrefix = "bed_overlap"
) {
  if (dim(bed)[2] < 6) {
    stop(
      "bed MUST be stranded, should have at least 6 columns: chrom, start, end, name, score, strand"
    )
  }
  bed <- bed[, 1:6]
  colnames(bed) <- c("chrom", "start", "end", "name", "score", "strand")
  bedGr <- makeGRangesFromDataFrame(
    df = bed,
    seqnames.field = "chrom",
    start.field = "start",
    end.field = "end",
    strand.field = "strand",
    starts.in.df.are.0based = TRUE,
    keep.extra.columns = FALSE,
    ignore.strand = FALSE
  )
  regionGr <- makeGRangesFromDataFrame(
    df = regions,
    seqnames.field = seqname,
    start.field = start,
    end.field = end,
    strand.field = strand,
    starts.in.df.are.0based = startsAre0based,
    keep.extra.columns = TRUE,
    ignore.strand = FALSE
  )
  overlaps <- findOverlaps(bedGr, regionGr, ignore.strand = FALSE)
  if (length(overlaps) == 0) {
    warning("No overlaps found between regionGr and bedGr.")
    return(regions)
  }
  intersectGr <- pintersect(
    bedGr[queryHits(overlaps)],
    regionGr[subjectHits(overlaps)]
  )
  # Add new columns to regionGr
  regionGr$hit_start <- 0
  regionGr$hit_end <- 0
  regionGr$hit_span <- 0
  regionGr$hit_fraction <- 0.0
  regionIdx <- subjectHits(overlaps)
  regionGr$hit_start[regionIdx] <- start(intersectGr)
  regionGr$hit_end[regionIdx] <- end(intersectGr)
  regionGr$hit_span[regionIdx] <- width(intersectGr)
  regionGr$hit_fraction[regionIdx] <-
    width(intersectGr) / width(bedGr[queryHits(overlaps)])
  # Prepare output data.frame
  allHits <- sort(regionGr) |>
    as.data.frame() |>
    select(-width)
  colnames(allHits) <- c(
    colnames(regions),
    paste0(columnPrefix, "_start"),
    paste0(columnPrefix, "_end"),
    paste0(columnPrefix, "_span"),
    paste0(columnPrefix, "_fraction")
  )
  allHits
}

#' @export
#' @importFrom methods as is
#' @importFrom dplyr if_else mutate
#' @importFrom GenomicRanges makeGRangesFromDataFrame
#' @importFrom GenomicRanges findOverlaps pintersect distanceToNearest sort
#' @importFrom S4Vectors queryHits subjectHits mcols
#' @importFrom IRanges width
#' @importFrom BiocGenerics start end strand
#' @title motif distance
#' @description Find overlap between regions and motifs in bed file, and
#'     for regions without motif overlap, compute the distance to the nearest.
#'     The motif bed file MUST be in bed6 format.
#' @param regions A data.frame containing the regions to be analyzed.
#'     See \code{\link[DEWSeq]{extractRegions}}
#' @param bed motif annotations in bed6 format
#' @param seqname The column name in \code{regions} that contains the sequence names (e.g. chromosome names). Default is "chromosome".
#' @param start The column name in \code{regions} that contains the start positions of the regions. Default is "region_begin".
#' @param end The column name in \code{regions} that contains the end positions of the regions. Default is "region_end".
#' @param strand The column name in \code{regions} that contains the strand information of the regions. Default is "strand".
#' @param name The column name in \code{regions} that contains the unique identifier for each region. Default is "regionStartId".
#' @param startsAre0based A logical value indicating whether the start positions in \code{regions} are 0-based (TRUE) or 1-based (FALSE). Default is TRUE.
#' @param columnPrefix A character string to prefix the new columns added to the output data.frame. Default is "motif".
#' @return A data.frame with the same columns as \code{regions} plus the following new columns:
#' \itemize{
#'   \item <<columnPrefix>>_count: The number of motifs overlapping with each region.
#'   \item <<columnPrefix>>_span: The total span of the overlapping motifs within each region.
#'   \item <<columnPrefix>>_fraction: The fraction of the region that is covered by the overlapping motifs.
#'   \item distance_to_nearest_<<columnPrefix>>: The distance from each region to the nearest motif. For regions that overlap with motifs, this value is set to 0. For regions that do not overlap with any motifs, this value is the distance to the nearest motif, with a negative sign if the nearest motif is upstream of the region (relative to strand).}
motifDistance <- function(
  regions,
  bed,
  seqname = "chromosome",
  start = "region_begin",
  end = "region_end",
  strand = "strand",
  name = "regionStartId",
  startsAre0based = TRUE,
  columnPrefix = "motif"
) {
  if (dim(bed)[2] < 6) {
    stop(
      "bed MUST be stranded, should have at least 6 columns: chrom, start, end, name, score, strand"
    )
  }
  bed <- bed[, 1:6]
  colnames(bed) <- c("chrom", "start", "end", "name", "score", "strand")
  bedGr <- makeGRangesFromDataFrame(
    df = bed,
    seqnames.field = "chrom",
    start.field = "start",
    end.field = "end",
    strand.field = "strand",
    starts.in.df.are.0based = TRUE,
    keep.extra.columns = FALSE,
    ignore.strand = FALSE
  )
  regionGr <- makeGRangesFromDataFrame(
    df = regions,
    seqnames.field = seqname,
    start.field = start,
    end.field = end,
    strand.field = strand,
    starts.in.df.are.0based = startsAre0based,
    keep.extra.columns = TRUE,
    ignore.strand = FALSE
  )
  names(regionGr) <- regions[[name]]
  ## find overlaps first
  ov <- findOverlaps(regionGr, bedGr, ignore.strand = FALSE)
  # new columns
  regionGr$motif_count <- tabulate(
    queryHits(ov),
    nbins = length(regionGr)
  )
  regionGr$motif_span <- 0
  regionGr$motifFraction <- 0.0
  if (length(ov) > 0) {
    motifSpans <- pintersect(
      regionGr[queryHits(ov)],
      bedGr[subjectHits(ov)]
    ) |>
      width() |>
      tapply(queryHits(ov), sum, default = 0)
    motifFraction <- motifSpans /
      width(bedGr[subjectHits(ov)]) |>
        tapply(queryHits(ov), sum, default = 0)
    motifIndx <- as.numeric(names(motifSpans))
    regionGr$motif_span[motifIndx] <- motifSpans
    regionGr$motifFraction[motifIndx] <- motifFraction
  }
  # compute distance to nearest motif for each region without motif
  noMotifGr <- regionGr[-queryHits(ov), ]
  distHits <- distanceToNearest(noMotifGr, bedGr, ignore.strand = FALSE)
  regionIdx <- queryHits(distHits)
  motif_idx <- subjectHits(distHits)
  distDf <- data.frame(
    strand = as.character(strand(noMotifGr[regionIdx])),
    r_start = start(noMotifGr[regionIdx]),
    r_end = end(noMotifGr[regionIdx]),
    m_start = start(bedGr[motif_idx]),
    m_end = end(bedGr[motif_idx]),
    dist = mcols(distHits)$distance
  ) |>
    mutate(
      dist_orient = if_else(
        ((strand == "+") & (m_end < r_start)) |
          ((strand == "-") & (m_start > r_end)),
        -dist,
        dist
      )
    )
  regionGr$nearest_motif_distance <- NA
  regionGr$nearest_motif_distance[queryHits(ov)] <- 0
  noMotifGr$nearest_motif_distance <- NA
  noMotifGr$nearest_motif_distance[queryHits(
    distHits
  )] <- distDf$dist_orient
  # Combine results
  prevHits <- setdiff(names(regionGr), names(noMotifGr))
  regionGr <- c(regionGr[prevHits], noMotifGr) |> sort()
  names(regionGr) <- NULL
  regionDf <- as.data.frame(regionGr) |>
    select(-width)
  colnames(regionDf) <- c(
    colnames(regions),
    paste0(columnPrefix, "_count"),
    paste0(columnPrefix, "_span"),
    paste0(columnPrefix, "_fraction"),
    paste0("distance_to_nearest_", columnPrefix)
  )
  regionDf
}
