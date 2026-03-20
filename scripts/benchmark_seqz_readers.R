#!/usr/bin/env Rscript

script_file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_file_arg) > 0L) {
  script_path <- normalizePath(sub("^--file=", "", script_file_arg[[1]]), mustWork = TRUE)
  repo_root <- dirname(dirname(script_path))
  candidate_libs <- c(
    file.path(repo_root, "ephemeral_build_testdata", "r_libs", "redesign_sequenza_300"),
    file.path(repo_root, "ephemeral_build_testdata", "r_libs", "run_sequenza_redesign"),
    file.path(repo_root, "ephemeral_build_testdata", "r_libs", "sequenza_vendor_probe")
  )
  existing_libs <- candidate_libs[file.exists(candidate_libs)]
  if (length(existing_libs) > 0L) {
    .libPaths(c(existing_libs, .libPaths()))
  }
}

suppressWarnings(suppressPackageStartupMessages(library(readr)))

parse_args <- function(args) {
  config <- list(
    prefixes = character(),
    files = character(),
    chromosomes = c("chr1", "chr10", "chr21"),
    modes = c("full", "gcstats"),
    iterations = 5L,
    seed = 1L
  )

  i <- 1L
  while (i <= length(args)) {
    arg <- args[[i]]
    if (arg == "--prefix") {
      i <- i + 1L
      config$prefixes <- c(config$prefixes, args[[i]])
    } else if (arg == "--file") {
      i <- i + 1L
      config$files <- c(config$files, args[[i]])
    } else if (arg == "--chromosomes") {
      i <- i + 1L
      config$chromosomes <- strsplit(args[[i]], split = ",", fixed = TRUE)[[1]]
    } else if (arg == "--modes") {
      i <- i + 1L
      config$modes <- strsplit(args[[i]], split = ",", fixed = TRUE)[[1]]
    } else if (arg == "--iterations") {
      i <- i + 1L
      config$iterations <- as.integer(args[[i]])
    } else if (arg == "--seed") {
      i <- i + 1L
      config$seed <- as.integer(args[[i]])
    } else if (arg %in% c("-h", "--help")) {
      cat(
        "Usage:\n",
        "  Rscript scripts/benchmark_seqz_readers.R [options]\n\n",
        "Options:\n",
        "  --prefix PREFIX         Partitioned seqz prefix (<prefix>_chrXX). Repeatable.\n",
        "  --file FILE             Direct partition file path. Repeatable.\n",
        "  --chromosomes LIST      Comma-separated chromosomes for --prefix.\n",
        "                         Default: chr1,chr10,chr21\n",
        "  --modes LIST            Comma-separated benchmark modes: full,gcstats\n",
        "                         Default: full,gcstats\n",
        "  --iterations N          Benchmark rounds per reader. Default: 5\n",
        "  --seed N                Random seed for reader order. Default: 1\n",
        "\nExamples:\n",
        "  Rscript scripts/benchmark_seqz_readers.R \\\n",
        "    --prefix ephemeral_build_testdata/out_wes_redesign300/seqz/tumor_vs_normal.small.seqz\n",
        "\n",
        "  Rscript scripts/benchmark_seqz_readers.R \\\n",
        "    --file ephemeral_build_testdata/out_wes_redesign300/seqz/tumor_vs_normal.small.seqz_chr1 \\\n",
        "    --modes full --iterations 10\n",
        sep = ""
      )
      quit(save = "no", status = 0L)
    } else {
      stop("Unknown argument: ", arg, call. = FALSE)
    }
    i <- i + 1L
  }

  if (length(config$prefixes) == 0L && length(config$files) == 0L) {
    default_prefix <- "ephemeral_build_testdata/out_wes_redesign300/seqz/tumor_vs_normal.small.seqz"
    if (file.exists(paste0(default_prefix, "_chr1"))) {
      config$prefixes <- default_prefix
    } else {
      stop("No --prefix or --file provided, and no default benchmark prefix found.", call. = FALSE)
    }
  }

  if (is.na(config$iterations) || config$iterations < 1L) {
    stop("--iterations must be an integer >= 1", call. = FALSE)
  }

  invalid_modes <- setdiff(config$modes, c("full", "gcstats"))
  if (length(invalid_modes) > 0L) {
    stop("Unsupported mode(s): ", paste(invalid_modes, collapse = ", "), call. = FALSE)
  }

  config
}

seqz_file_cases <- function(prefixes, files, chromosomes) {
  cases <- list()

  for (prefix in prefixes) {
    for (chr_name in chromosomes) {
      path <- paste0(prefix, "_", chr_name)
      if (!file.exists(path)) {
        next
      }
      label <- paste0(basename(prefix), "::", chr_name)
      cases[[length(cases) + 1L]] <- list(path = path, label = label)
    }
  }

  for (path in files) {
    if (!file.exists(path)) {
      next
    }
    cases[[length(cases) + 1L]] <- list(path = path, label = basename(path))
  }

  if (length(cases) == 0L) {
    stop("No readable benchmark input files found.", call. = FALSE)
  }

  cases
}

readr_colspec_to_colclasses <- function(col_types) {
  mapping <- c(
    c = "character",
    i = "integer",
    d = "numeric",
    n = "numeric",
    l = "logical",
    T = "POSIXct",
    D = "Date",
    t = "character",
    `_` = "NULL",
    `-` = "NULL",
    `?` = NA_character_
  )

  res <- unname(mapping[strsplit(col_types, split = "", fixed = TRUE)[[1]]])
  if (any(is.na(res))) {
    stop("Unsupported readr col_types spec: ", col_types, call. = FALSE)
  }
  res
}

full_col_names <- c(
  "chromosome", "position", "base.ref", "depth.normal",
  "depth.tumor", "depth.ratio", "Af", "Bf", "zygosity.normal",
  "GC.percent", "good.reads", "AB.normal", "AB.tumor",
  "tumor.strand"
)
full_col_types <- "ciciidddcddccc"
full_col_classes <- readr_colspec_to_colclasses(full_col_types)

gc_col_types <- "c--dd----d----"
gc_col_classes <- readr_colspec_to_colclasses(gc_col_types)
gc_kept_col_names <- paste0("X", which(gc_col_classes != "NULL"))

read_full_readr <- function(path) {
  readr::read_tsv(
    file = path,
    col_types = full_col_types,
    skip = 1,
    n_max = Inf,
    col_names = full_col_names,
    progress = FALSE
  )
}

read_full_base_simple <- function(path) {
  utils::read.delim(
    file = path,
    sep = "\t",
    header = FALSE,
    skip = 1,
    col.names = full_col_names,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

read_full_base_typed <- function(path) {
  utils::read.delim(
    file = path,
    sep = "\t",
    header = FALSE,
    skip = 1,
    col.names = full_col_names,
    colClasses = full_col_classes,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

read_full_table_typed <- function(path) {
  utils::read.table(
    file = path,
    sep = "\t",
    header = FALSE,
    skip = 1,
    col.names = full_col_names,
    colClasses = full_col_classes,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    comment.char = "",
    quote = ""
  )
}

read_gc_readr <- function(path) {
  readr::read_tsv(
    file = path,
    col_types = gc_col_types,
    col_names = FALSE,
    skip = 1,
    n_max = Inf,
    progress = FALSE
  )
}

read_gc_base_simple <- function(path) {
  x <- utils::read.delim(
    file = path,
    sep = "\t",
    header = FALSE,
    skip = 1,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  x <- x[, c(1, 4, 5, 10), drop = FALSE]
  names(x) <- gc_kept_col_names
  x
}

read_gc_base_typed <- function(path) {
  x <- utils::read.delim(
    file = path,
    sep = "\t",
    header = FALSE,
    skip = 1,
    colClasses = gc_col_classes,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  names(x) <- gc_kept_col_names
  x
}

read_gc_table_typed <- function(path) {
  x <- utils::read.table(
    file = path,
    sep = "\t",
    header = FALSE,
    skip = 1,
    colClasses = gc_col_classes,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    comment.char = "",
    quote = ""
  )
  names(x) <- gc_kept_col_names
  x
}

mode_readers <- list(
  full = list(
    readr_tsv_current = read_full_readr,
    base_read_delim_simple = read_full_base_simple,
    base_read_delim_typed = read_full_base_typed,
    base_read_table_typed = read_full_table_typed
  ),
  gcstats = list(
    readr_tsv_current = read_gc_readr,
    base_read_delim_simple = read_gc_base_simple,
    base_read_delim_typed = read_gc_base_typed,
    base_read_table_typed = read_gc_table_typed
  )
)

class_signature <- function(x) {
  paste(vapply(x, FUN = function(col) class(col)[1], FUN.VALUE = character(1)), collapse = ",")
}

safe_equal <- function(reference, candidate) {
  ref_df <- as.data.frame(reference, stringsAsFactors = FALSE)
  cand_df <- as.data.frame(candidate, stringsAsFactors = FALSE)
  names_equal <- identical(names(ref_df), names(cand_df))
  classes_equal <- identical(class_signature(ref_df), class_signature(cand_df))
  eq <- tryCatch(
    all.equal(ref_df, cand_df, check.attributes = FALSE),
    error = function(e) e
  )
  if (isTRUE(eq) && names_equal && classes_equal) {
    list(ok = TRUE, note = "OK")
  } else if (isTRUE(eq)) {
    notes <- character()
    if (!names_equal) {
      notes <- c(notes, "column names differ")
    }
    if (!classes_equal) {
      notes <- c(notes, "column classes differ")
    }
    list(ok = FALSE, note = paste(notes, collapse = "; "))
  } else if (inherits(eq, "error")) {
    list(ok = FALSE, note = conditionMessage(eq))
  } else {
    list(ok = FALSE, note = paste(eq, collapse = "; "))
  }
}

benchmark_case <- function(case_path, case_label, mode_name, readers, iterations) {
  reference <- readers[[1L]](case_path)
  file_size <- file.info(case_path)$size
  rows <- list()
  samples <- setNames(vector("list", length(readers)), names(readers))

  for (iter in seq_len(iterations)) {
    for (reader_name in sample(names(readers))) {
      gc()
      timer <- system.time(result <- readers[[reader_name]](case_path))
      if (is.null(samples[[reader_name]])) {
        samples[[reader_name]] <- result
      }
      rows[[length(rows) + 1L]] <- data.frame(
        case = case_label,
        mode = mode_name,
        reader = reader_name,
        iteration = iter,
        elapsed_sec = unname(timer[["elapsed"]]),
        user_sec = unname(timer[["user.self"]]),
        system_sec = unname(timer[["sys.self"]]),
        stringsAsFactors = FALSE
      )
    }
  }

  timing <- do.call(rbind, rows)
  summaries <- lapply(names(readers), FUN = function(reader_name) {
    sample_obj <- samples[[reader_name]]
    eq <- safe_equal(reference, sample_obj)
    subset_timing <- timing[timing$reader == reader_name, , drop = FALSE]
    data.frame(
      case = case_label,
      file = case_path,
      mode = mode_name,
      reader = reader_name,
      iterations = iterations,
      elapsed_median_sec = median(subset_timing$elapsed_sec),
      elapsed_min_sec = min(subset_timing$elapsed_sec),
      elapsed_max_sec = max(subset_timing$elapsed_sec),
      file_size_mb = round(file_size / 1024^2, 3),
      rows = nrow(sample_obj),
      cols = ncol(sample_obj),
      object_size_mb = round(as.numeric(utils::object.size(sample_obj)) / 1024^2, 3),
      classes = class_signature(sample_obj),
      matches_readr = eq$ok,
      note = eq$note,
      stringsAsFactors = FALSE
    )
  })

  do.call(rbind, summaries)
}

main <- function() {
  config <- parse_args(commandArgs(trailingOnly = TRUE))
  set.seed(config$seed)

  cases <- seqz_file_cases(
    prefixes = config$prefixes,
    files = config$files,
    chromosomes = config$chromosomes
  )

  cat("Benchmarking seqz readers\n")
  cat("Iterations per reader:", config$iterations, "\n")
  cat("Modes:", paste(config$modes, collapse = ", "), "\n")
  cat("Files:\n")
  for (case in cases) {
    cat("  -", case$label, "=>", case$path, "\n")
  }
  cat("\n")

  results <- list()
  for (mode_name in config$modes) {
    readers <- mode_readers[[mode_name]]
    for (case in cases) {
      cat("Running", mode_name, "on", case$label, "\n")
      results[[length(results) + 1L]] <- benchmark_case(
        case_path = case$path,
        case_label = case$label,
        mode_name = mode_name,
        readers = readers,
        iterations = config$iterations
      )
    }
  }

  summary_table <- do.call(rbind, results)
  summary_table <- summary_table[order(summary_table$mode, summary_table$case,
      summary_table$elapsed_median_sec), ]
  row.names(summary_table) <- NULL

  cat("\nSummary\n")
  print(summary_table, row.names = FALSE)

  csv_path <- file.path(
    "ephemeral_build_testdata",
    paste0("seqz_reader_benchmark_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv")
  )
  dir.create(dirname(csv_path), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(summary_table, file = csv_path, row.names = FALSE)
  cat("\nWrote CSV summary to:", csv_path, "\n")
}

main()
