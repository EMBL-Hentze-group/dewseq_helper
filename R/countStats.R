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
#' each vector contains
#'     the samples belonging to a specific group. The names of the list elements
#'     will be used as group identifiers.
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
        if (!is.list(sampleGroup) || inherits(sampleGroup, "data.frame")) {
            stop("sampleGroup must be a list of character vectors.")
        }
        sampleNames <- unlist(sampleGroup, use.names = FALSE)
        if (anyDuplicated(sampleNames) != 0L) {
            stop("Sample names in sampleGroup must be unique.")
        }
        sampleMap <- data.frame(
            samples = sampleNames,
            group = rep(names(sampleGroup), lengths(sampleGroup))
        )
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
    stats <- .summarizer(perSample, colOrder = colOrder)
    if (!is.null(sampleMap)) {
        perGroup <- perSample |>
            inner_join(, y = sampleMap, by = "samples") |>
            mutate(samples = group) |>
            select(-group) |>
            .summarizer()
        stats <- left_join(stats, perGroup, by = "regionStartId")
    }
    stats
}

#' @keywords internal
#' @importFrom stats median
#' @importFrom dplyr summarise pull
#' @importFrom tidyr pivot_wider
#' @importFrom tidyselect all_of
#' @description
#' summarise the given data.frame
#' @param df data.frame to summarise,
#'    should have columns: counts, regionStartId, samples
#' @param colOrder character vector specifying the desired order
#'     of samples in the output
#' @noRd
.summarizer <- function(df, colOrder = NULL) {
    if (is.null(colOrder)) {
        colOrder <- pull(df, samples) |>
            unique() |>
            sort()
    }
    df <- df |>
        summarise(
            sum = sum(counts),
            median = median(counts),
            mean = mean(counts),
            .by = c(regionStartId, samples)
        ) |>
        pivot_wider(names_from = samples, values_from = c(median, mean, sum))

    outOrder <- c(
        paste(
            c("median", "mean", "sum"),
            rep(colOrder, each = 3L),
            sep = "_"
        )
    )
    outOrder <- c("regionStartId", outOrder)
    df <- df |>
        select(all_of(outOrder))
    df
}
