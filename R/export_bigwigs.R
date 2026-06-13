.run_system <- function(cmd, error_message = "System command failed", verbose = FALSE) {

  if (verbose) {
    message("Running: ", cmd)
  }

  status <- system(cmd)

  if (!identical(status, 0L)) {
    stop(
      error_message,
      "\nCommand:\n",
      cmd,
      call. = FALSE
    )
  }

  invisible(status)
}

.check_dir_arg <- function(x, arg_name) {
  if (missing(x) || is.null(x) || !is.character(x) || length(x) != 1) {
    stop(arg_name, " must be a single character path.", call. = FALSE)
  }
}

.check_norm_method <- function(normMethod) {
  match.arg(
    normMethod,
    choices = c("none", "ncells", "cpm", "cp10k")
  )
}

.check_required_metadata <- function(object, cols) {
  missing_cols <- setdiff(cols, colnames(object@meta.data))

  if (length(missing_cols) > 0) {
    stop(
      "Missing metadata column(s): ",
      paste(missing_cols, collapse = ", "),
      call. = FALSE
    )
  }
}

.check_genome_match <- function(object, assay, genome) {

  object_genome <- tryCatch(
    unique(as.character(GenomeInfoDb::genome(object[[assay]]))),
    error = function(e) character()
  )

  object_genome <- object_genome[
    !is.na(object_genome) &
      nzchar(object_genome)
  ]

  if (
    length(object_genome) > 0 &&
    !(genome %in% object_genome)
  ) {
    warning(
      "Provided genome ('", genome,
      "') does not match genome stored in assay '", assay, "' ('",
      paste(object_genome, collapse = ", "),
      "'). Continuing with chromosome lengths present in the object.",
      call. = FALSE
    )
  }

  invisible(TRUE)
}

.get_fragment_path <- function(object, tmpdir) {

  frag_files <- unique(unlist(lapply(
    Signac::Fragments(object),
    function(x) Signac::GetFragmentData(x)
  )))

  if (length(frag_files) == 0) {
    stop("No fragment files found in object.")
  }

  if (!all(file.exists(frag_files))) {

    missing_files <- frag_files[!file.exists(frag_files)]

    stop(
      "Fragment files do not exist:\n",
      paste(missing_files, collapse = "\n"),
      call. = FALSE
    )
  }

  if (length(frag_files) == 1) {
    return(frag_files[1])
  }

  message("Multiple fragment files detected: ", length(frag_files))
  message("Merging them temporarily for BigWig export...")

  merged_frag_path <- file.path(tmpdir, "merged_fragments_for_bigwig.tsv.gz")

  cmd_merge <- paste(
    "gzip -dc",
    paste(shQuote(frag_files), collapse = " "),
    "| gzip -c >",
    shQuote(merged_frag_path)
  )

  .run_system(
    cmd_merge,
    error_message = "Failed to merge fragment files."
  )

  if (!file.exists(merged_frag_path)) {
    stop("Merged fragment file was not created: ", merged_frag_path, call. = FALSE)
  }

  merged_frag_path
}

# -----------------------------------------------------------------------------
# Internal: split fragments in one pass
# -----------------------------------------------------------------------------

split_fragments_one_pass <- function(
    object,
    assay,
    genome = "hg38",
    group_table,
    group_col = "group",
    cell_col = "CB",
    minCells = 5,
    maxCells = NULL,
    outdir,
    tmpdir,
    chunk_size = 100000
) {

  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  dir.create(tmpdir, recursive = TRUE, showWarnings = FALSE)

  Seurat::DefaultAssay(object) <- assay
  GenomeInfoDb::genome(object) <- genome

  bed_input_path <- .get_fragment_path(object, tmpdir)

  malformed_count <- 0
  malformed_examples <- character()

  cellGroups <- split(
    group_table[[cell_col]],
    group_table[[group_col]]
  )

  cellGroups <- lapply(cellGroups, unique)

  if (!is.null(maxCells)) {
    cellGroups <- lapply(cellGroups, function(x) {
      if (length(x) <= maxCells) x else sample(x, maxCells)
    })
  }

  if (!is.null(minCells)) {
    cellGroups <- Filter(function(x) length(x) >= minCells, cellGroups)
  }

  if (length(cellGroups) == 0) {
    stop("No groups left after minCells/maxCells filtering.", call. = FALSE)
  }

  group_names <- names(cellGroups)

  cb_to_groups <- new.env(hash = TRUE, parent = emptyenv())

  for (grp in group_names) {
    cb_clean <- sub("-1$", "", cellGroups[[grp]])

    for (cb in cb_clean) {
      existing <- cb_to_groups[[cb]]
      cb_to_groups[[cb]] <- c(existing, grp)
    }
  }

  out_conns <- lapply(
    group_names,
    function(grp) {
      file(file.path(tmpdir, paste0(grp, ".tsv")), open = "w")
    }
  )
  names(out_conns) <- group_names

  message("Reading fragments once and dispatching to groups...")

  con <- pipe(paste("gzip -dc", shQuote(bed_input_path)), open = "r")

  n_in <- 0
  n_out <- 0

  repeat {

    lines <- readLines(con, n = chunk_size)

    if (length(lines) == 0) {
      break
    }

    n_in <- n_in + length(lines)

    fields <- strsplit(lines, "\t", fixed = TRUE)
    valid <- lengths(fields) >= 4

    if (!all(valid)) {

      n_bad <- sum(!valid)
      malformed_count <- malformed_count + n_bad

      new_examples <- lines[!valid]

      if (length(malformed_examples) < 5) {
        malformed_examples <- c(
          malformed_examples,
          new_examples[seq_len(min(
            length(new_examples),
            5 - length(malformed_examples)
          ))]
        )
      }
    }

    fields <- fields[valid]
    lines_valid <- lines[valid]

    if (length(lines_valid) == 0) {
      next
    }

    cb_vec <- vapply(fields, function(x) x[[4]], character(1))
    cb_clean_vec <- sub("-1$", "", cb_vec)

    for (i in seq_along(lines_valid)) {

      grps <- cb_to_groups[[cb_clean_vec[i]]]

      if (!is.null(grps)) {
        for (grp in grps) {
          writeLines(lines_valid[i], out_conns[[grp]])
          n_out <- n_out + 1
        }
      }
    }

    if (n_in %% 1000000 < chunk_size) {
      message("Processed ", n_in, " fragments; written ", n_out, " group-fragments")
    }
  }

  close(con)

  for (conn in out_conns) {
    close(conn)
  }

  if (malformed_count > 0) {

    message("Skipped ", malformed_count, " malformed fragment lines.")

    message("Examples of malformed lines:")

    for (x in malformed_examples) {
      if (nchar(x) == 0) {
        message("  <EMPTY LINE>")
      } else {
        message("  ", x)
      }
    }
  }

  message("Finished: processed ", n_in, " fragments; written ", n_out, " group-fragments")

  for (grp in group_names) {

    tsv_i <- file.path(tmpdir, paste0(grp, ".tsv"))

    if (!file.exists(tsv_i)) {
      warning("Missing grouped TSV: ", tsv_i, call. = FALSE)
      next
    }

    gz_i <- paste0(tsv_i, ".gz")

    .run_system(
      sprintf(
        "sort -k1,1 -k2,2n -k3,3n %s | gzip -f > %s",
        shQuote(tsv_i),
        shQuote(gz_i)
      ),
      error_message = paste("Failed to sort/gzip grouped fragments for", grp)
    )

    if (!file.exists(gz_i)) {
      stop("Grouped gzipped fragment file was not created: ", gz_i, call. = FALSE)
    }

    unlink(tsv_i)
  }

  merged_frag_path <- file.path(tmpdir, "merged_fragments_for_bigwig.tsv.gz")

  if (file.exists(merged_frag_path)) {
    unlink(merged_frag_path)
  }

  created_files <- file.path(tmpdir, paste0(group_names, ".tsv.gz"))

  missing_created <- created_files[!file.exists(created_files)]

  if (length(missing_created) > 0) {
    stop(
      "Some grouped fragment files were not created:\n",
      paste(missing_created, collapse = "\n"),
      call. = FALSE
    )
  }

  invisible(group_names)
}
# -----------------------------------------------------------------------------
# Internal: convert grouped tsv.gz to bed
# -----------------------------------------------------------------------------

.convert_grouped_tsv_to_bed <- function(tmpdir) {

  frag_files <- list.files(
    tmpdir,
    pattern = "\\.tsv\\.gz$",
    full.names = TRUE
  )

  for (f in frag_files) {

    bed_f <- sub("\\.tsv\\.gz$", ".bed", f)

    .run_system(
      sprintf(
        "gzip -dc %s | awk 'BEGIN{OFS=\"\\t\"}{print $1,$2,$3,$4}' > %s",
        shQuote(f),
        shQuote(bed_f)
      ),
      error_message = paste("Failed to convert grouped fragments to BED:", f)
    )

    if (!file.exists(bed_f)) {
      stop("BED file was not created: ", bed_f, call. = FALSE)
    }
  }
}

# -----------------------------------------------------------------------------
# Internal: export BigWigs from grouped BED files
# -----------------------------------------------------------------------------

export_bw_from_bed_groups <- function(
    object,
    assay = "ATAC",
    genome = "hg38",
    group_names,
    normMethod = "ncells",
    tileSize = 200,
    cutoff = 4,
    chromosome = "primary",
    threads = 8,
    outdir,
    tmpdir
) {

  Seurat::DefaultAssay(object) <- assay
  GenomeInfoDb::genome(object) <- genome

  if (chromosome == "primary") {
    prim_chr <- names(GenomeInfoDb::seqlengths(object)[
      !grepl("_alt|_fix|_random|chrUn", names(GenomeInfoDb::seqlengths(object)))
    ])
    GenomeInfoDb::seqlevels(object) <- prim_chr
  }

  availableChr <- names(GenomeInfoDb::seqlengths(object))

  if (length(availableChr) == 0) {
    stop("No chromosome lengths found. Check that seqinfo/seqlengths are set for the object.", call. = FALSE)
  }

  chromLengths <- GenomeInfoDb::seqlengths(object)

  tiles <- suppressWarnings({

    chromSizes <- GenomicRanges::GRanges(
      seqnames = availableChr,
      IRanges::IRanges(
        start = rep(1, length(availableChr)),
        end = as.numeric(chromLengths)
      )
    )

    unlist(
      GenomicRanges::slidingWindows(
        chromSizes,
        width = tileSize,
        step = tileSize
      )
    )
  })

  avai_threads <- ifelse(threads <= 1, 1, threads - 1)

  future::plan("multisession", workers = avai_threads)

  covFiles <- suppressWarnings(
    future.apply::future_lapply(
      group_names,
      .createBWGroup,
      availableChr = availableChr,
      tiles = tiles,
      normBy = NULL,
      tileSize = tileSize,
      normMethod = normMethod,
      cutoff = cutoff,
      outdir = outdir,
      tmpdir = tmpdir,
      chromLengths = chromLengths
    )
  )

  future::plan("sequential")

  covFiles
}

.createBWGroup <- function(
    groupNamei,
    availableChr,
    tiles,
    normBy,
    tileSize,
    normMethod,
    cutoff,
    outdir,
    tmpdir,
    chromLengths
) {

  normMethod <- match.arg(
    normMethod,
    choices = c("none", "ncells", "cpm", "cp10k")
  )

  frag_path <- file.path(tmpdir, paste0(groupNamei, ".bed"))

  if (!file.exists(frag_path)) {
    stop("Missing grouped fragment BED file: ", frag_path)
  }

  fragi <- rtracklayer::import(frag_path, format = "bed")
  cellGroupi <- unique(fragi$name)

  n_cells <- length(cellGroupi)
  n_fragments <- length(fragi)

  covFile <- file.path(
    outdir,
    paste0(
      groupNamei,
      "-TileSize-",
      tileSize,
      "-normMethod-",
      normMethod,
      ".bw"
    )
  )

  covList <- lapply(seq_along(availableChr), function(k) {

    chr_i <- availableChr[k]
    fragik <- fragi[as.character(GenomeInfoDb::seqnames(fragi)) == chr_i]
    tilesk <- tiles[as.character(GenomeInfoDb::seqnames(tiles)) == chr_i]

    if (length(fragik) == 0) {

      tilesk$reads <- 0

    } else {

      nTiles <- chromLengths[chr_i] / tileSize

      if (nTiles %% 1 != 0) {
        nTiles <- trunc(nTiles) + 1
      }

      matchID <- S4Vectors::match(S4Vectors::mcols(fragik)$name, cellGroupi)

      mat <- Matrix::sparseMatrix(
        i = c(
          trunc(IRanges::start(fragik) / tileSize),
          trunc(IRanges::end(fragik) / tileSize)
        ) + 1,
        j = as.vector(c(matchID, matchID)),
        x = rep(1, 2 * length(fragik)),
        dims = c(nTiles, n_cells)
      )

      if (!is.null(cutoff)) {
        mat@x[mat@x > cutoff] <- cutoff
      }

      tile_counts <- Matrix::rowSums(mat)

      if (normMethod == "none") {

        tilesk$reads <- tile_counts

      } else if (normMethod == "ncells") {

        tilesk$reads <- tile_counts / n_cells

      } else if (normMethod == "cpm") {

        tilesk$reads <- tile_counts * 1e6 / n_fragments

      } else if (normMethod == "cp10k") {

        tilesk$reads <- tile_counts * 1e4 / n_fragments
      }
    }

    IRanges::coverage(tilesk, weight = tilesk$reads)[[chr_i]]
  })

  names(covList) <- availableChr
  covList <- S4Vectors::SimpleList(covList)
  covList <- methods::as(covList, "RleList")

  rtracklayer::export.bw(
    object = covList,
    con = covFile
  )

  if (!file.exists(covFile)) {
    stop("BigWig file was not created: ", covFile, call. = FALSE)
  }

  if (file.info(covFile)$size == 0) {
    stop("BigWig file is empty: ", covFile, call. = FALSE)
  }

  covFile
}



# -----------------------------------------------------------------------------
# Public wrapper 1: many metadata columns in one fragment pass
# -----------------------------------------------------------------------------


#' Export pseudobulk BigWig tracks from multiple metadata columns
#'
#' @description
#' Creates pseudobulk BigWig files from a Signac/Seurat object by grouping cells
#' according to one or more metadata columns. Fragments are read once and
#' dispatched to all requested groups.
#'
#' @details
#' The genome is tiled into fixed-width windows of `tileSize` base pairs. Fragment
#' ends are counted in each tile and aggregated across all cells in each group.
#'
#' Four normalization methods are available:
#'
#' - `"none"`: raw pseudobulk tile counts.
#' - `"ncells"`: tile counts divided by the number of cells in the group. This
#'   represents average signal per cell.
#' - `"cpm"`: tile counts divided by the total number of fragments in the group
#'   and multiplied by 1e6. This is bulk-like CPM normalization and is usually
#'   appropriate for genome-browser visualization.
#' - `"cp10k"`: same as `"cpm"`, but scaled to 10,000 fragments instead of 1e6.
#'
#' The `cutoff` argument optionally clips the contribution of each individual
#' cell to each genomic tile before aggregation. For example, `cutoff = 4` means
#' that if one cell contributes more than 4 counts to the same tile, its value is
#' capped at 4. This can reduce the influence of cells with extreme local coverage.
#' Use `cutoff = NULL` to disable clipping and keep all counts.
#'
#' The `genome` argument is used for metadata and validation only.
#' No genome annotation is downloaded by the package. Chromosome names and
#' lengths are obtained from the Seqinfo stored in the input object, which must
#' therefore contain valid genomic annotations. Any organism can be processed,
#' provided that appropriate chromosome information is already present in the
#' Seurat/Signac object.
#'
#' @param object A Seurat object containing a Signac chromatin assay and fragment files.
#' @param assay Name of the chromatin assay to use, with fragment paths present.
#' @param group_cols Character vector of metadata columns used to define groups.
#' @param genome Genome name, e.g. `"hg38"` or `"mm10"`.
#' @param outdir Output directory for BigWig files.
#' @param tmpdir Temporary directory for intermediate grouped fragments.
#' @param keep_split_fragments Logical. If `TRUE`, keep intermediate grouped fragment files in `tmpdir`.
#'   If `FALSE`, delete `tmpdir` after BigWig export.
#' @param group_prefix Optional prefix added to output group names.
#' @param minCells Minimum number of cells required per group.
#' @param maxCells Optional maximum number of cells sampled per group. Use `NULL` to keep all cells.
#' @param tileSize Tile size in base pairs.
#' @param normMethod Normalization method. One of `"none"`, `"ncells"`, `"cpm"`, `"cp10k"`.
#' @param cutoff Maximum per-cell tile count before aggregation. Use `NULL` to disable clipping.
#' @param chromosome `"primary"` to keep primary chromosomes only, or `"all"`.
#' @param threads Number of workers used during BigWig export.
#' @param chunk_size Number of fragment lines read at once.
#'
#' @examples
#' \dontrun{
#' export_multi_group_bigwigs(
#'   object = seurat,
#'   assay = "bin_50k_h3k27me3",
#'   group_cols = c(
#'     "cell_type",
#'     "treatment",
#'     "mouse"
#'   ),
#'   genome = "hg38",
#'   outdir = "my_path/bigwigs",
#'   tmpdir = "my_path/bigwig_tmp",
#'   normMethod = "cpm",
#'   tileSize = 200,
#'   group_prefix = "h3k27me3",
#'   cutoff = NULL,
#'   threads = 12
#' )
#' }
#'
#' @export
export_multi_group_bigwigs <- function(
    object,
    assay,
    group_cols,
    genome = "hg38",
    outdir,
    tmpdir,
    keep_split_fragments = FALSE,
    group_prefix = NULL,
    minCells = 5,
    maxCells = NULL,
    tileSize = 200,
    normMethod = "ncells",
    cutoff = NULL,
    chromosome = "primary",
    threads = 8,
    chunk_size = 100000
) {

  normMethod <- .check_norm_method(normMethod)
  chromosome <- match.arg(chromosome, choices = c("primary", "all"))

  message(
    "scBigWig ",
    tryCatch(
      as.character(utils::packageVersion("scBigWig")),
      error = function(e) "development"
    ),
    " | normalization = ", normMethod,
    " | tileSize = ", tileSize,
    " bp"
  )

  .check_dir_arg(outdir, "outdir")
  .check_dir_arg(tmpdir, "tmpdir")
  .check_required_metadata(object, group_cols)

  if (!is.numeric(tileSize) || length(tileSize) != 1 || tileSize <= 0) {
    stop("tileSize must be a positive numeric value.", call. = FALSE)
  }

  if (!is.numeric(threads) || length(threads) != 1 || threads < 1) {
    stop("threads must be a positive numeric value.", call. = FALSE)
  }

  if (!is.numeric(chunk_size) || length(chunk_size) != 1 || chunk_size < 1) {
    stop("chunk_size must be a positive numeric value.", call. = FALSE)
  }

  if (!is.logical(keep_split_fragments) || length(keep_split_fragments) != 1) {
    stop("keep_split_fragments must be TRUE or FALSE.", call. = FALSE)
  }

  if (!assay %in% names(object@assays)) {
    stop("Assay not found in object: ", assay, call. = FALSE)
  }

  .check_genome_match(object, assay, genome)

  if (!is.numeric(minCells) || length(minCells) != 1 || minCells < 1) {
    stop("minCells must be a positive numeric value.", call. = FALSE)
  }

  if (!is.null(maxCells)) {
    if (!is.numeric(maxCells) || length(maxCells) != 1 || maxCells < minCells) {
      stop("maxCells must be NULL or a numeric value >= minCells.", call. = FALSE)
    }
  }

  md_list <- list()

  if (!"CB" %in% colnames(object@meta.data)) {
    warning("No CB column found. Using rownames instead.", call. = FALSE)
  }

  for (group_col in group_cols) {

    vals <- as.character(object@meta.data[[group_col]])
    keep <- !is.na(vals)

    group_labels <- paste(group_col, vals, sep = "_")

    if (!is.null(group_prefix)) {
      group_labels <- paste(group_prefix, group_labels, sep = "_")
    }

    group_labels <- gsub("[^A-Za-z0-9_.-]", "_", group_labels)

    cb <- if ("CB" %in% colnames(object@meta.data)) {
      object@meta.data[keep, "CB"]
    } else {
      rownames(object@meta.data)[keep]
    }

    md_list[[group_col]] <- data.frame(
      CB = cb,
      group = group_labels[keep],
      stringsAsFactors = FALSE
    )
  }

  group_table <- dplyr::bind_rows(md_list)

  message("Number of cell/group assignments:")
  print(table(group_table$group))

  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  dir.create(tmpdir, recursive = TRUE, showWarnings = FALSE)

  exported_groups <- split_fragments_one_pass(
    object = object,
    assay = assay,
    genome = genome,
    group_table = group_table,
    group_col = "group",
    cell_col = "CB",
    minCells = minCells,
    maxCells = maxCells,
    outdir = outdir,
    tmpdir = tmpdir,
    chunk_size = chunk_size
  )
  .convert_grouped_tsv_to_bed(tmpdir)

  cov_files <- export_bw_from_bed_groups(
    object = object,
    assay = assay,
    genome = genome,
    group_names = exported_groups,
    normMethod = normMethod,
    tileSize = tileSize,
    cutoff = cutoff,
    chromosome = chromosome,
    threads = threads,
    outdir = outdir,
    tmpdir = tmpdir
  )

  unlink(file.path(tmpdir, "*.bed"))

  if (keep_split_fragments) {
    message("BigWigs saved to: ", normalizePath(outdir, mustWork = FALSE))
    message("Split fragment files saved to: ", normalizePath(tmpdir, mustWork = FALSE))
  } else {
    unlink(tmpdir, recursive = TRUE)
    message("BigWigs saved to: ", normalizePath(outdir, mustWork = FALSE))
    message("Temporary split fragment files deleted.")
  }

  gc()

  cov_files
}


# -----------------------------------------------------------------------------
# Public wrapper 2: one metadata column
# -----------------------------------------------------------------------------

#' Export pseudobulk BigWig tracks from one metadata column
#'
#' @details
#' The genome is tiled into fixed-width windows of `tileSize` base pairs. Fragment
#' ends are counted in each tile and aggregated across all cells in each group.
#'
#' Four normalization methods are available:
#'
#' - `"none"`: raw pseudobulk tile counts.
#' - `"ncells"`: tile counts divided by the number of cells in the group. This
#'   represents average signal per cell.
#' - `"cpm"`: tile counts divided by the total number of fragments in the group
#'   and multiplied by 1e6. This is bulk-like CPM normalization and is usually
#'   appropriate for genome-browser visualization.
#' - `"cp10k"`: same as `"cpm"`, but scaled to 10,000 fragments instead of 1e6.
#'
#' The `cutoff` argument optionally clips the contribution of each individual
#' cell to each genomic tile before aggregation. For example, `cutoff = 4` means
#' that if one cell contributes more than 4 counts to the same tile, its value is
#' capped at 4. This can reduce the influence of cells with extreme local coverage.
#' Use `cutoff = NULL` to disable clipping and keep all counts.
#'
#' The `genome` argument is used for metadata and validation only.
#' No genome annotation is downloaded by the package. Chromosome names and
#' lengths are obtained from the Seqinfo stored in the input object, which must
#' therefore contain valid genomic annotations. Any organism can be processed,
#' provided that appropriate chromosome information is already present in the
#' Seurat/Signac object.
#'
#' @inheritParams export_multi_group_bigwigs
#' @param groupBy Single metadata column used to define groups.
#'
#' @examples
#' \dontrun{
#' export_group_bigwigs(
#'   object = seurat,
#'   assay = "bin_50k_h3k4me1",
#'   groupBy = "cell_type",
#'   genome = "hg38",
#'   outdir = "my_path/bigwigs",
#'   tmpdir = "my_path/bigwig_tmp",
#'   normMethod = "cpm",
#'   tileSize = 200,
#'   group_prefix = "h3k4me1_cell_type",
#'   threads = 8
#' )
#' }
#'
#' @export
export_group_bigwigs <- function(
    object,
    assay,
    groupBy,
    genome = "hg38",
    outdir,
    tmpdir,
    keep_split_fragments = FALSE,
    group_prefix = NULL,
    minCells = 5,
    maxCells = NULL,
    tileSize = 200,
    normMethod = "ncells",
    cutoff = NULL,
    chromosome = "primary",
    threads = 8,
    chunk_size = 100000
) {

  normMethod <- .check_norm_method(normMethod)
  chromosome <- match.arg(chromosome, choices = c("primary", "all"))

  message(
    "scBigWig ",
    tryCatch(
      as.character(utils::packageVersion("scBigWig")),
      error = function(e) "development"
    ),
    " | normalization = ", normMethod,
    " | tileSize = ", tileSize,
    " bp"
  )

  if (!groupBy %in% colnames(object@meta.data)) {
    stop("groupBy column not found in metadata: ", groupBy)
  }

  .check_dir_arg(outdir, "outdir")
  .check_dir_arg(tmpdir, "tmpdir")
  .check_required_metadata(object, groupBy)

  if (!is.numeric(tileSize) || length(tileSize) != 1 || tileSize <= 0) {
    stop("tileSize must be a positive numeric value.", call. = FALSE)
  }

  if (!is.numeric(threads) || length(threads) != 1 || threads < 1) {
    stop("threads must be a positive numeric value.", call. = FALSE)
  }

  if (!is.numeric(chunk_size) || length(chunk_size) != 1 || chunk_size < 1) {
    stop("chunk_size must be a positive numeric value.", call. = FALSE)
  }

  if (!is.logical(keep_split_fragments) || length(keep_split_fragments) != 1) {
    stop("keep_split_fragments must be TRUE or FALSE.", call. = FALSE)
  }

  if (!assay %in% names(object@assays)) {
    stop("Assay not found in object: ", assay, call. = FALSE)
  }

  .check_genome_match(object, assay, genome)

  if (!is.numeric(minCells) || length(minCells) != 1 || minCells < 1) {
    stop("minCells must be a positive numeric value.", call. = FALSE)
  }

  if (!is.null(maxCells)) {
    if (!is.numeric(maxCells) || length(maxCells) != 1 || maxCells < minCells) {
      stop("maxCells must be NULL or a numeric value >= minCells.", call. = FALSE)
    }
  }

  vals <- as.character(object@meta.data[[groupBy]])
  keep <- !is.na(vals)

  group_labels <- vals

  if (!is.null(group_prefix)) {
    group_labels <- paste(group_prefix, group_labels, sep = "_")
  }

  group_labels <- gsub("[^A-Za-z0-9_.-]", "_", group_labels)

  cb <- if ("CB" %in% colnames(object@meta.data)) {
    object@meta.data[keep, "CB"]
  } else {
    rownames(object@meta.data)[keep]
  }

  if (!"CB" %in% colnames(object@meta.data)) {
    warning(
      "No CB column found. Using rownames instead.",
      call. = FALSE
    )
  }

  group_table <- data.frame(
    CB = cb,
    group = group_labels[keep],
    stringsAsFactors = FALSE
  )

  message("Number of cell/group assignments:")
  print(table(group_table$group))

  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  dir.create(tmpdir, recursive = TRUE, showWarnings = FALSE)

  exported_groups <- split_fragments_one_pass(
    object = object,
    assay = assay,
    genome = genome,
    group_table = group_table,
    group_col = "group",
    cell_col = "CB",
    minCells = minCells,
    maxCells = maxCells,
    outdir = outdir,
    tmpdir = tmpdir,
    chunk_size = chunk_size
  )

  .convert_grouped_tsv_to_bed(tmpdir)

  cov_files <- export_bw_from_bed_groups(
    object = object,
    assay = assay,
    genome = genome,
    group_names = exported_groups,
    normMethod = normMethod,
    tileSize = tileSize,
    cutoff = cutoff,
    chromosome = chromosome,
    threads = threads,
    outdir = outdir,
    tmpdir = tmpdir
  )

  unlink(file.path(tmpdir, "*.bed"))

  if (keep_split_fragments) {
    message("BigWigs saved to: ", normalizePath(outdir, mustWork = FALSE))
    message("Split fragment files saved to: ", normalizePath(tmpdir, mustWork = FALSE))
  } else {
    unlink(tmpdir, recursive = TRUE)
    message("BigWigs saved to: ", normalizePath(outdir, mustWork = FALSE))
    message("Temporary split fragment files deleted.")
  }

  gc()

  cov_files
}

