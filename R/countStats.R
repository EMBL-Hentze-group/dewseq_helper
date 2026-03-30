#' @export
#' @importFrom methods as is
#' @importFrom dplyr select mutate inner_join left_join group_by
#' @importFrom dplyr ungroup summarise
#' @importFrom tidyr pivot_longer pivot_wider unnest
#' @importFrom tidyselect all_of
#' @title region count stats
#' @description Calculate the median, mean, and sum of normalized counts
#'     per sample for each region.
#' @param regions A data.frame containing the regions to be analyzed.
#'     See \code{\link[DEWSeq]{extractRegions}}
#' @param counts A data.frame containing counts per window.
#'     use: assay(dewseq_obj, normalized=TRUE) |> as.data.frame() |>
#'       rownames_to_column("unique_id")
#' @param countsIdCol column name in \code{counts} with unique identifiers
#' @param colOrder A character vector specifying the desired order
#'      of samples in the output. Default is \code{NULL},
#'      which will keep the order as in the input \code{counts} data.frame.
#' @param sampleGroup A named list of character vectors
#'     each vector contains the samples belonging to a specific group.
#'     The names of the list elements will be used as group identifiers.
#' @return A data.frame with the following columns:
#' \itemize{
#'     \item regionStartId: unique identifier for each region
#'     \item median_sampleName: median of counts for each sample
#'     \item mean_sampleName: mean of counts for each sample
#'     \item sum_sampleName: sum of counts for each sample
#'     \item median_groupName: median of counts for each group
#'           (if sampleGroup is provided)
#'     \item mean_groupName: mean of counts for each group
#'        (if sampleGroup is provided)
#'     \item sum_groupName: sum of counts for each group
#'           (if sampleGroup is provided)
#' }
regionCountStats <- function(
  regions,
  counts,
  countsIdCol = "unique_id",
  colOrder = NULL,
  sampleGroup = NULL
) {
    regRequired <- c("regionStartId", "unique_ids")
    if (!all(regRequired %in% colnames(regions))) {
        stop(
            "regions data.frame must contain the following columns: ",
            toString(regRequired)
        )
    }
    if (!(countsIdCol %in% colnames(counts))) {
        stop(
            "counts data.frame must contain the following column:",
            countsIdCol
        )
    }
    sampleMap <- NULL
    if (!is.null(sampleGroup)) {
        sampleMap <- .sampleGroupToDf(sampleGroup)
    }
    perSample <- regions |>
        select(regionStartId, unique_ids) |>
        mutate(unique_id = strsplit(unique_ids, split = ", ")) |>
        select(regionStartId, unique_id) |>
        unnest(cols = unique_id) |>
        left_join(, y = counts, by = countsIdCol) |>
        select(!all_of(countsIdCol)) |>
        pivot_longer(
            !regionStartId,
            names_to = "samples",
            values_to = "counts"
        )
    statsDf <- .summarizer(perSample, colOrder = colOrder)
    if (!is.null(sampleMap)) {
        perGroup <- perSample |>
            inner_join(, y = sampleMap, by = "samples") |>
            mutate(samples = group) |>
            select(-group) |>
            .summarizer()
        statsDf <- left_join(statsDf, perGroup, by = "regionStartId")
    }
    statsDf
}

#' keywords internal
#' @description
#' Convert a named list of character vectors into
#'     a data.frame mapping samples to groups.
#' @param sampleGroup A named list of character vectors
#'     where each vector contains the samples belonging to a specific group.
#' @noRd
.sampleGroupToDf <- function(sampleGroup) {
    if (!is.list(sampleGroup) || inherits(sampleGroup, "data.frame")) {
        stop("sampleGroup must be a list of character vectors.")
    }
    sampleNames <- unlist(sampleGroup, use.names = FALSE)
    if (anyDuplicated(sampleNames) != 0L) {
        stop("Sample names in sampleGroup must be unique.")
    }
    if (any(names(sampleGroup) %in% sampleNames)) {
        stop("Group names in sampleGroup must not overlap with sample names.")
    }
    sampleMap <- data.frame(
        samples = sampleNames,
        group = rep(names(sampleGroup), lengths(sampleGroup))
    )
    sampleMap
}

#' @keywords internal
#' @importFrom stats median
#' @importFrom dplyr summarise pull
#' @importFrom tidyr pivot_wider
#' @importFrom tidyselect all_of
#' @description
#' summarise the given data.frame
#' @param df data.frame to summarise,
#'    should have columns: idCol, counts, samples
#' @param idCol column name in df with unique identifiers for regions
#' @param colOrder character vector specifying the desired order
#'     of samples in the output
#' @noRd
.summarizer <- function(df, idCol = "regionStartId", colOrder = NULL) {
    if (is.null(colOrder)) {
        colOrder <- pull(df, samples) |>
            unique() |>
            sort()
    } else {
        if (anyDuplicated(colOrder) != 0L) {
            stop("Duplicate sample names in colOrder!")
        }
        usamples <- pull(df, samples) |>
            unique()
        if (!all(colOrder %in% usamples)) {
            stop("All sample names in colOrder are not present in sample!")
        }
    }
    requiredCols <- c(idCol, "counts", "samples")
    if (!all(requiredCols %in% colnames(df))) {
        stop(
            "Input data.frame must contain the following columns: ",
            toString(requiredCols)
        )
    }
    df <- df |>
        summarise(
            sum = sum(counts),
            median = median(counts),
            mean = mean(counts),
            .by = all_of(c(idCol, "samples"))
        ) |>
        pivot_wider(names_from = samples, values_from = c(median, mean, sum))

    outOrder <- c(
        paste(
            c("median", "mean", "sum"),
            rep(colOrder, each = 3L),
            sep = "_"
        )
    )
    outOrder <- c(idCol, outOrder)
    df <- df |>
        select(all_of(outOrder))
    df
}

#' @export
#' @importFrom methods as is
#' @importFrom dplyr select mutate inner_join left_join
#' @importFrom tidyr pivot_longer
#' @importFrom tidyselect all_of
#' @title window count stats
#' @description for each window, append the median, mean,
#'    and sum of normalized counts per group to individual window counts
#' @param windows A data.frame containing the windows to be analyzed.
#'     See \code{\link[DEWSeq]{resultsDEWSeq}}
#' @param counts A data.frame containing counts per window.
#'    use: assay(dewseq_obj, normalized=TRUE) |> as.data.frame() |>
#'       rownames_to_column("unique_id")
#' @param countsIdCol unique identifier column name in \code{windows}
#'    and \code{counts} data.frames
#' @param sampleGroup A named list of character vectors
#' #' @param sampleGroup A named list of character vectors
#'     each vector contains the samples belonging to a specific group.
#'     The names of the list elements will be used as group identifiers.
#' @return A data.frame with the following columns:
#' \itemize{
#'     \item unique_id: unique identifier for each region
#'    \item sampleName: per window count for each sample
#'     \item median_groupName: median of counts for each group
#'           (if sampleGroup is provided)
#'     \item mean_groupName: mean of counts for each group
#'        (if sampleGroup is provided)
#'     \item sum_groupName: sum of counts for each group
#'           (if sampleGroup is provided)
#' }
windowCountStats <- function(
  windows,
  counts,
  countsIdCol = "unique_id",
  sampleGroup = NULL
) {
    if (!(countsIdCol %in% colnames(windows))) {
        stop(
            "windows data.frame must contain the following column:",
            countsIdCol
        )
    }
    if (!(countsIdCol %in% colnames(counts))) {
        stop(
            "counts data.frame must contain the following column:",
            countsIdCol
        )
    }
    sampleMap <- NULL
    if (!is.null(sampleGroup)) {
        sampleMap <- .sampleGroupToDf(sampleGroup)
    }
    statsDf <- counts |>
        filter(.data[[countsIdCol]] %in% windows[[countsIdCol]])
    if (nrow(statsDf) == 0L) {
        stop("No matching unique_id found between windows and counts.")
    }
    if (!is.null(sampleMap)) {
        perGroup <- statsDf |>
            pivot_longer(
                !all_of(countsIdCol),
                names_to = "samples",
                values_to = "counts"
            ) |>
            inner_join(, y = sampleMap, by = "samples") |>
            mutate(samples = group) |>
            select(-group) |>
            .summarizer(df = _, idCol = countsIdCol)
        statsDf <- left_join(statsDf, perGroup, by = countsIdCol)
    }
    statsDf
}
