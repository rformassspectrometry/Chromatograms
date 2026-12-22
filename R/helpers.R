#' Here are the helper functions used in the package.
#' Please add a description of the function and the methods in which it is
#' used.

#' @note
#' Used for:
#' - `backendMerge()`
#'
#' @author Johannes Rainer
#' @importFrom MsCoreUtils vapply1c rbindFill
#' @noRd
.df_combine <- function(objects) {
    if (length(objects) == 1) {
        return(objects[[1]])
    }
    if (!all(vapply1c(objects, class) == class(objects[[1]]))) {
        stop("Can only merge backends of the same type: ", class(objects[[1]]))
    }
    res <- objects[[1]]
    pv <- names(.peaksData(res)[[1]])
    for (i in 2:length(objects)) {
        res@chromData <- rbindFill(.chromData(res), .chromData(objects[[i]]))
        pv2 <- peaksVariables(objects[[i]])
        if (length(pv) == length(pv2) && all(pv == pv2)) {
            res@peaksData <- c(.peaksData(res), .peaksData(objects[[i]]))
        } else {
            stop(
                "Provided objects have different sets of peak variables. ",
                "Combining such objects is currently not supported."
            )
        }
    }
    res
}

#' Fast rbind for lists of data.frames using `data.table::rbindlist()`.
#' Always returns a plain `data.frame`.
#' @importFrom data.table rbindlist
#' @noRd
.fast_rbind <- function(lst) {
  if (length(lst) == 0L) return(data.frame())
  as.data.frame(rbindlist(lst, use.names = TRUE, fill = TRUE))
}

#' Helper function to check the order and data types of columns
#'
#' @note:
#' used in:
#' - `validPeaksData()`
#' @noRd
.check_column_order_and_types <- function(df, expected_cols, expected_types) {
    if (!identical(colnames(df)[seq_len(2)], expected_cols)) {
        return(paste0("Columns should be in the order 'rtime', 'intensity'."))
    }
    invalid_cols <- vapply(expected_cols, function(col) {
        !is(df[[col]], expected_types[[col]])
    }, logical(1))
    if (any(invalid_cols)) {
        invalid_col_names <- expected_cols[invalid_cols]
        return(paste0(
            "The peaksData variable(s) ", paste(invalid_col_names,
                collapse = ", "
            ),
            " have the wrong data type."
        ))
    }
    return(NULL)
}

#' Helper function to check the properties of the 'rtime' column.
#'
#' @note:
#' used in:
#' - `validPeaksData()`
#' @noRd
.check_rtime <- function(df) {
    if (nrow(df) == 0) {
        return(NULL)
    }
    if (any(is.na(df$rtime))) {
        return("'rtime' column contains NA values.")
    }

    if (!all(diff(df$rtime) > 0)) {
        return("'rtime' column is not strictly increasing.") ## does it need to strictly increase ?
    }

    return(NULL)
}

#' Function to apply the processing queue to the backend, return a peaksData.
#' Used in:
#' - `peaksData(Chromatograms())`
#' - `applyProcessing()`
#'
#' It takes a backend and a preprocessingQueue and applies it. It returns
#' then the backend. This function might need to be  refined later in case the
#' backend is `readOnly == TRUE`.
#'
#' @importFrom BiocParallel bplapply SerialParam
#' @noRd
.run_process_queue <- function(object, queue, f = factor(),
    BPPARAM = SerialParam()) {
    BPPARAM <- backendBpparam(object, BPPARAM)
    if (!length(f) || length(levels(f)) == 1) {
        for (i in seq_along(queue)) {
            object <- do.call(queue[[i]]@FUN, c(object, queue[[i]]@ARGS))
        }
        return(object)
    }
    if (!is(f, "factor")) stop("f must be a factor")
    if (length(f) != length(object)) {
        stop(
            "length 'f' has to be equal to the length of 'object' (",
            length(object), ")"
        )
    }
    processed_data <- bplapply(split(object, f), function(x) {
        for (i in seq_along(queue)) {
            x <- do.call(queue[[i]]@FUN, c(x, queue[[i]]@ARGS))
        }
        x
    }, BPPARAM = BPPARAM)
    backendMerge(processed_data)
}

#' Function to validate each peaksData entry
#'
#' @note:
#' used in:
#' - `validPeaksData()`
#' @noRd
.validate_entry <- function(df, i, expected_cols, expected_types) {
    msgs <- NULL
    if (!is.data.frame(df)) {
        msgs <- c(msgs, paste0(
            "Entry ", i, ": all 'peaksData' ",
            "entries should ",
            "be of class 'data.frame'"
        ))
    } else {
        msgs <- c(
            msgs, .check_column_order_and_types(
                df, expected_cols,
                expected_types
            ),
            .check_rtime(df)
        )
    }
    return(msgs)
}

#' Function to validate the processingQueue slot of a `Chromatograms` object
#'
#' Used in:
#' - `validObject(Chromatograms())`
#' @importFrom MsCoreUtils vapply1l
#' @noRd
.valid_processing_queue <- function(x) {
    if (length(x) && !all(vapply1l(x, inherits, "ProcessingStep"))) {
        stop("'processingQueue' should only contain ProcessingStep objects.")
    }
    NULL
}

#' function to loop through  query column and check if within corresponding
#' ranges. Return an index of the corresponding matches.
#' Used in:
#' - `filterPeaksData()`: looped through the list of data.frame
#' - `filterChromData()`
#' @importFrom MsCoreUtils between
#' @noRd
.filter_ranges <- function(query, ranges, match) {
    nc <- ncol(query)
    nr <- nrow(query)
    if (length(ranges) != 2 * nc) {
        stop(
            "Length of 'ranges' needs to be twice the length of the ",
            "parameter 'query'"
        )
    }

    # Compute within_ranges for each column of the query
    within_ranges <- vapply(seq_len(nc), function(i) {
        pairs <- c(ranges[2 * i - 1], ranges[2 * i])
        between(query[[i]], pairs)
    }, logical(nrow(query)))

    if (match == "all") {
        if (nr == 1) {
            return(as.integer(all(within_ranges)))
        }
        return(which(rowSums(within_ranges) == nc))
    }
    if (nr == 1) {
        return(as.integer(any(within_ranges)))
    }
    return(which(rowSums(within_ranges) > 0))
}

#' Used in:
#' - `filterPeaksData()`
#' @noRd
.logging <- function(x, ...) {
    c(x, paste0(..., " [", date(), "]"))
}

#' Used In:
#' - `ChromBackendMzR()`
#' @noRd
.check_mzR_package <- function() {
    if (!requireNamespace("mzR", quietly = TRUE)) {
        stop(
            "The use of 'ChromBackendMzR' requires package 'mzR'. ",
            "Install it using 'BiocManager::install(\"mzR\")'"
        )
    }
}

#' Function to create chromData form mzml file
#' Used In:
#' - `backendInitialize()` for `ChromBackendMzR` class
#' Helper function to format chromatographic data from mzR files.
#' @noRd
.mzR_format_chromData <- function(file) {
    .check_mzR_package()
    msd <- mzR::openMSfile(file)
    on.exit(mzR::close(msd))
    tmp <- mzR::chromatogramHeader(msd)
    colnames(tmp)[colnames(tmp) ==
        "chromatogramIndex"] <- "chromIndex"
    colnames(tmp)[colnames(tmp) ==
        "precursorCollisionEnergy"] <- "collisionEnergy"
    colnames(tmp)[colnames(tmp) ==
        "productIsolationWindowTargetMZ"] <- "productMz"
    colnames(tmp)[colnames(tmp) ==
        "precursorIsolationWindowTargetMZ"] <- "precursorMz"
    tmp$dataOrigin <- file
    tmp
}

#' Used In:
#' - `peaksData()` for `ChromBackendMzR` class
#' @noRd
.get_chrom_data <- function(fl, idx) {
    .check_mzR_package()
    msd <- mzR::openMSfile(fl)
    on.exit(mzR::close(msd))
    mzR::chromatogram(msd, idx, drop = FALSE)
}

#' Helper function to plot a single chromatogram.
#' @note:
#' Used in:
#' - `plotChromatograms()`
#' - `plotChromatogramsOverlay()`
#'
#' @importFrom graphics plot.new plot.window plot.xy axis box title par
#' @importFrom grDevices dev.hold dev.flush xy.coords n2mfrow
#' @noRd
.plot_single_chromatogram <- function(x, xlab = "rtime (s)",
    ylab = "intensity",
    type = "l", xlim = numeric(),
    ylim = numeric(),
    main = paste("m/z", round(mz(x), 1)),
    col = "#00000080", add = FALSE,
    axes = TRUE, frame.plot = axes,
    orientation = 1, ...) {
    v <- peaksData(x)[[1L]]
    rts <- v$rtime
    raw_ints <- v[, "intensity"]
    ints <- orientation * raw_ints
    if (!length(xlim)) {
        xlim <- range(rts, na.rm = TRUE)
    }
    if (!length(ylim)) {
        ylim <- range(orientation * c(0, max(abs(ints), na.rm = TRUE)))
    }
    if (any(is.infinite(xlim))) {
        xlim <- c(0, 0)
    }
    if (any(is.infinite(ylim))) {
        ylim <- c(0, 0)
    }
    if (!add) {
        dev.hold()
        on.exit(dev.flush())
        plot.new()
        plot.window(xlim = xlim, ylim = ylim)
    }
    if (!add) {
        if (axes) {
            axis(side = 1, ...)
            axis(side = 2, ...)
        }
        if (frame.plot) {
            box(...)
        }
        title(main = main, xlab = xlab, ylab = ylab, ...)
    }
    plot.xy(xy.coords(rts, ints), type = type, col = col, ...)
}

#' Helper function to ggplot/ggiraph a single chromatogram.
#' @note:
#' Used in:
#' - `ggplotChromatograms()`
#' - `ggplotChromatogramsOverlay()`
#'
#' @importFrom ggplot2 ggplot geom_line geom_point scale_color_manual labs aes
#' @importFrom ggplot2 theme theme_bw facet_wrap scale_y_continuous as_labeller
#' @importFrom ggplot2 element_blank xlim ylim ggtitle expand_limits
#'
#' @noRd
.ggplot_single_chromatogram <- function(x, xlab = "rtime (s)",
        ylab = "intensity",
        xlim = numeric(),
        ylim = numeric(),
        main = paste("m/z", round(mz(x), 1)),
        col = "#00000080", add = FALSE,
        pch = 20, cex = 5, lwd = 1.5, bs = 16, asp = 1/2,
        orientation = 1, axes = TRUE, frame.plot = axes,
        interactive = FALSE, ...) {
    if (interactive && !requireNamespace("ggiraph", quietly = TRUE))
        stop("Required package 'ggiraph' for the interactivity is missing. ",
                "Please install it and try again.", call. = FALSE)

    if (interactive)
        ggiraph::set_girafe_defaults(
            opts_zoom = ggiraph::opts_zoom(min = 1, max = 4),
            opts_tooltip = ggiraph::opts_tooltip(
                css = "padding:3px;background-color:#333333;color:white;"),
            opts_sizing = ggiraph::opts_sizing(rescale = TRUE),
            opts_toolbar = ggiraph::opts_toolbar(saveaspng = TRUE,
                                        position = "topright",
                                        delay_mouseout = 5000, fixed = TRUE),

        )

    v <- as.data.frame.Chromatograms(x)
    v$intensity_orient <- orientation * v[, "intensity"]

    gg <- ggplot(v, aes(x = rtime, y = intensity_orient))

    if (interactive)
        gg <- gg +
            ggiraph::geom_line_interactive(
                        aes(group = index, color = index, data_id = index),
                        linewidth = lwd, na.rm = TRUE, hover_nearest = TRUE) +
            ggiraph::geom_point_interactive(
                        aes(group = index, color = index, data_id = index,
                        tooltip = paste0("index: ", index,
                                        "\nintensity: ", round(intensity, 2),
                                        "\nrtime: ", round(rtime, 2))
                        ),
                        size = cex, shape = pch, na.rm = TRUE,
                        hover_nearest = TRUE)
    else
        gg <- gg +
            geom_line(aes(group = index, color = index),
                        linewidth = lwd, na.rm = TRUE) +
            geom_point(aes(group = index, color = index),
                        size = cex, shape = pch, na.rm = TRUE)

    gg <- gg +
        scale_color_manual(values = col) +
        labs(x = xlab, y = ylab) +
        theme_bw(base_size = bs) +
        theme(legend.position = "none", panel.grid = element_blank(),
              aspect.ratio = asp)

    if(!add) {
        if(length(main))
            titles <- main
        else
            titles <- paste0("m/z: ", round(mz(x), 1))

        names(titles) <- seq_along(x)

        gg <- gg +
            theme(strip.background = element_blank())

        if (interactive)
            gg <- gg +
                ggiraph::facet_wrap_interactive(index ~ ., scales = "free",
                                                labeller = as_labeller(titles))
        else
            gg <- gg +
                facet_wrap(index~., scales = "free",
                        labeller = as_labeller(titles))
    } else {
        gg <- gg + ggtitle(main)
    }
    gg <- gg + expand_limits(y = 0)

    if (length(xlim))
        gg <- gg + xlim(xlim)
    if (length(ylim))
        gg <- gg + ylim(ylim)
    if (!axes) {
        gg <- gg +
            theme(axis.text = element_blank(), axis.ticks = element_blank(),
                axis.line = element_blank())
    }
    if (!frame.plot) {
        gg <- gg +
            theme(panel.border = element_blank())
    }
    gg
}

#' Helper function to made a 3D ggplot chromatogram.
#' @note:
#' Used in:
#' - `ggplotChromatograms3D()`
#'
#' @importFrom stats ave
#'
#' @importFrom ggplot2 ggplot aes geom_segment geom_ribbon geom_line geom_text
#' @importFrom ggplot2 theme_classic scale_y_continuous scale_x_continuous
#' @importFrom ggplot2 labs coord_cartesian scale_fill_manual
#' @importFrom ggplot2 scale_color_manual theme element_blank
#'
#' @importFrom grDevices hcl.colors
#'
#' @author Gabriele Tomè, Guillaume Patoine
#'
#' @noRd
.plot3D_chromatogram <- function(x, z = "index",
        xlab = "rtime (s)", ylab = "intensity",
        xlim = numeric(), ylim = numeric(),
        main = paste("m/z", round(mz(x), 1)),
        col = NULL, colorBy = character(),
        lwd = 1.5, bs = 16, asp = rep(1/30, 2),
        showIndex = TRUE, orientation = 1){
    if (z == "mz") {
        v <- as.data.frame.Chromatograms(x, chromVariables = c("mz", colorBy))
        ## Levels sorted by m/z, so the traces are drawn from back to front
        v$index <- factor(v$index, levels = unique(v$index[order(v$mz)]))
        v$z_mz <- v$mz
        v$label <- v$mz
    } else {
        v <- as.data.frame.Chromatograms(x, chromVariables = colorBy)
        v$label <- v$index
    }
    v$intensity_orient <- orientation * v[, "intensity"]

    ## Colour group of each data point
    if (length(colorBy)) {
        v$color_by <- factor(v[[colorBy]], exclude = NULL)
        levels(v$color_by)[is.na(levels(v$color_by))] <- "NA"
        ngroups <- nlevels(v$color_by)
        if (!is.null(col) && length(col) != ngroups) {
            warning("'col' has ", length(col), " colour(s) but '", colorBy,
                    "' has ", ngroups, " groups. Using the default palette.",
                    call. = FALSE)
            col <- NULL
        }
        if (is.null(col))
            col <- hcl.colors(ngroups, "Dark 3")
        names(col) <- levels(v$color_by)
    } else {
        v$color_by <- as.character(v$index)
        if (is.null(col))
            col <- "#00000080"
        if (length(col) != length(x))
            col <- rep(col[1], length(x))
        names(col) <- seq_along(x)
    }

    ## Filter the rtime
    if (length(xlim) == 2)
        v <- v[v$rtime >= xlim[1] & v$rtime <= xlim[2], ]

    if (length(asp) == 1)
        asp <- rep(asp, 2)

    ## Get limits for the 3D perspective
    limits <- .data_limits_3D(v, asp = asp, ylim = ylim)
    v <- .clip_traces(v, limits$ylims)
    ## Shift the chromatograms to get the 3D perspective
    v <- .shift_chromatograms_3D(v, asp = asp, limits = limits)
    v$index <- factor(v$index, levels = rev(levels(v$index)))
    ## Get the grid for the 3D perspective
    grids <- .grid_3D(v, asp = asp, l = limits)

    ## Data frame with labels position
    labels_pos <- v[v$rtime == ave(v$rtime, v$index, FUN = max), ]

    gg <- ggplot(v, aes(x = rtime, ymin = ymin, ymax = intensity_orient,
                    group = index, color = color_by, fill = color_by)) +
        geom_segment(data = grids$bg_grid,
                    aes(x = x1, y = y1, xend = x2, yend = y2),
                    color = "grey80", linewidth = 0.3, linetype = 2,
                    inherit.aes = FALSE, na.rm = TRUE) +
        geom_segment(data = grids$base_grid,
                    aes(x = x1, y = y1, xend = x2, yend = y2),
                    color = "grey20", linewidth = 0.5, linetype = 1,
                    inherit.aes = FALSE, na.rm = TRUE) +
        geom_ribbon(alpha = 0.35, color = NA, na.rm = TRUE) +
        geom_line(aes(y = ifelse(outside, NA, intensity_orient)),
                    linewidth = lwd, na.rm = TRUE)

    if (showIndex)
        gg <- gg + geom_text(data = labels_pos,
                aes(y = intensity_orient, label = label), color = "black",
                hjust = 0, nudge_x = 0.02, size = bs*0.4, lineheight = 0.65,
                na.rm = TRUE)

    gg <- gg +
        theme_classic(base_size = bs) +
        scale_y_continuous(breaks = limits$yticks) +
        scale_x_continuous(breaks = limits$xticks,
                            limits = c(NA, limits$xmax)) +
        labs(x = xlab, y = ylab, title = main) +
        coord_cartesian(expand = FALSE, clip = "off") +
        scale_color_manual(values = col, name = colorBy) +
        scale_fill_manual(values = col, name = colorBy) +
        theme(axis.line = element_blank(), axis.ticks = element_blank(),
            legend.position = if (length(colorBy)) "right" else "none")

    gg
}

#' Calculate the limits of the data in the 3D perspective
#'
#' @param dat `data.frame` of Chromatograms object
#' @param asp `numeric` ratio of the y-axis to the x-axis
#'
#' @returns `list` with the limits of the data in the 3D perspective
#'
#' @author Gabriele Tomè, Guillaume Patoine
#'
#' @noRd
.data_limits_3D <- function(dat, asp = rep(1/3, 2), ylim = numeric()) {
    offlab <- levels(dat$index)
    ## Data limits
    xlims <- range(dat$rtime)
    xran <- xlims[2] - xlims[1]
    xticks <- pretty(xlims, 4)
    xticks <- xticks[xticks < xlims[2]]
    interx <- xlims[1] + (length(offlab) + 1) * asp[1] * xran

    ylims <- range(dat$intensity_orient, na.rm = TRUE)
    if (length(ylim) == 2)
        ylims[is.finite(ylim)] <- ylim[is.finite(ylim)]
    yran <- ylims[2] - ylims[1]
    yticks <- pretty(ylims, 4)
    yticks <- yticks[yticks < ylims[2]]
    intery <- (length(offlab) + 1) * asp[2] * yran

    ## figure limits (top rigth)
    xtot <- interx + xran
    ytot <- intery + yran

    ## expand for labels
    xmax <- xtot + max(nchar(as.character(offlab))) * xran / 100

    list(
        xlims = xlims, xran = xran, xticks = xticks, interx = interx,
        ylims = ylims, yran = yran, yticks = yticks, intery = intery,
        xtot = xtot, ytot = ytot, xmax = xmax
    )
}

#' Build the grid for the 3D plot
#'
#' @param dat `data.frame` of Chromatograms object
#' @param asp `numeric` ratio of the y-axis to the x-axis
#' @param limits `list` with the limits of the data in the 3D perspective
#'
#' @returns `list` with 2 `data.frame`:
#' - `base_grid`: with the base axis segments,
#' - `bg_grid`: with the 3D gridlines segments
#'
#' @author Gabriele Tomè, Guillaume Patoine
#'
#' @noRd
.grid_3D <- function(dat, asp = rep(1/3, 2),
                    l = .data_limits_3D(dat, asp)) {
    offlab <- levels(dat$index)
    ## Segments representing the axis:
    ## diagonal (z), horizontal (x), vertical (y)
    base_grid <- data.frame(
        x1 = c(l$xlims[1], l$interx, l$interx),
        x2 = c(l$interx, l$xtot, l$interx),
        y1 = c(l$ylims[1], l$intery, l$intery),
        y2 = c(l$intery, l$intery, l$ytot))

    ## interx offset
    ixo <- l$interx - l$xlims[1]
    ## 3D gridlines
    bg_grid <- rbind(
        ## Lines on diagonal plane
        data.frame(
            x1 = l$xticks[-1], x2 = ixo + l$xticks[-1],
            y1 = base_grid[1,]$y1, y2 = base_grid[1,]$y2
        ),
        data.frame(
            x1 = base_grid[1,]$x1, x2 = base_grid[1,]$x2,
            y1 = l$yticks[-1], y2 = l$intery + l$yticks[-1]
        ),
        ## Lines on horizontal plane
        data.frame(
            x1 = l$interx, x2 = l$xtot,
            y1 = l$intery + l$yticks[-1], y2 = l$intery + l$yticks[-1]
        ),
        ## Lines on vertical plane
        data.frame(
            x1 = l$xlims[1] + asp[1] * l$xran * seq_len(length(offlab)),
            x2 = l$xlims[1] + asp[1] * l$xran * seq_len(length(offlab)),
            y1 = asp[2] * l$yran * seq_len(length(offlab)),
            y2 = asp[2] * l$yran * seq_len(length(offlab)) + l$yran
        ),
        data.frame(
            x1 = ixo + l$xticks[-1], x2 = ixo + l$xticks[-1],
            y1 = l$intery, y2 = l$ytot
        )
    )

    list(base_grid = base_grid, bg_grid = bg_grid)
}

#' Clip each chromatogram to the intensity limits
#'
#' @param v `data.frame` of Chromatograms object
#' @param ylim `numeric` with the lower and upper intensity limits
#'
#' @returns `data.frame` with intensities capped to `ylim`, points added where
#' a trace crosses a limit and a `logical` column `outside` flagging the
#' capped points
#'
#' @author Gabriele Tomè
#'
#' @noRd
.clip_traces <- function(v, ylim) {
    res <- lapply(split(v, v$index, drop = TRUE), function(d) {
        for (b in ylim) {
            ## Distance of each point from the limit
            y <- d$intensity_orient - b
            ## Finds neighbouring points crossing the limit
            i <- which(y[-length(y)] * y[-1] < 0)
            new <- d[i, ]
            ## Used to compute the crossing's rtime
            f <- y[i] / (y[i] - y[i + 1])
            new$rtime <- d$rtime[i] + f * (d$rtime[i + 1] - d$rtime[i])
            new$intensity_orient <- rep(b, length(i))
            d <- rbind(d, new)
        }
        d
    })
    v <- do.call(rbind, res)
    v$outside <- v$intensity_orient > ylim[2]
    v$intensity_orient <- pmin(pmax(v$intensity_orient, ylim[1]), ylim[2])
    v
}

#' Shift chromatograms to get the 3D perspective
#'
#' @param dat `data.frame` of Chromatograms object
#' @param asp `numeric` ratio of the y-axis to the x-axis
#' @param limits `list` with the limits of the data in the 3D perspective
#'
#' @returns `data.frame` with shifted chromatograms
#'
#' @author Gabriele Tomè, Guillaume Patoine
#'
#' @noRd
.shift_chromatograms_3D <- function(dat, asp = rep(1/3, 2),
                                    limits = .data_limits_3D(dat, asp)) {
    ## Shift the rtime and the intensity for each group to match the angle of
    ## the 3D perspective
    offlab <- levels(dat$index)
    idx_offset <- match(dat$index, offlab)
    if ("z_mz" %in% names(dat)) {
        x <- dat$z_mz
        rng <- range(x, na.rm = TRUE)
        to <- c(1, length(offlab))
        idx_offset <- if (diff(rng) == 0) {
                rep(1, length(x))
            } else {
                (x - rng[1]) / diff(rng) * diff(to) + to[1]
            }
    }
    ## Filter possible NA values
    sel <- !is.na(idx_offset)

    dat$rtime[sel] <- dat$rtime[sel] + asp[1] * limits$xran * idx_offset[sel]
    dat$intensity_orient[sel] <-
            dat$intensity_orient[sel] + asp[2] * limits$yran * idx_offset[sel]
    dat$ymin[sel] <- asp[2] * limits$yran * idx_offset[sel]

    dat
}

#' @title Convert a chromatogram object to a data.frame.
#'
#' @description
#' Returns a `data.frame` in long format with one row per data point and
#' columns `rtime`, `intensity` and `index`. `index` is a `factor` with the
#' position of the chromatogram within `x` (`seq_along(x)`) and uniquely
#' identifies each chromatogram.
#'
#' To add additional chromatogram variables (e.g. `"mz"`) request them through
#' the `chromVariables` parameter.
#'
#' @param x Chromatograms object.
#'
#' @param row.names optional row names for the returned `data.frame`. Must be
#'     equal to the number of rows in the returned `data.frame`.
#'
#' @param optional currently ignored; present for consistency with the
#'     [base](as.data.frame) generic.
#'
#' @param chromVariables `character` with the names of additional
#'     chromatogram variables (available in `chromVariables(x)`) to be
#'     added as columns from `chromData(x)`.
#'
#' @param ... currently ignored.
#'
#' @importFrom data.table rbindlist
#'
#' @author Gabriele Tomè
#'
#' @export
as.data.frame.Chromatograms <- function(x, row.names = NULL, optional = FALSE,
                                        chromVariables = character(), ...) {
    v_l <- peaksData(x)
    names(v_l) <- seq_along(v_l)

    v <- as.data.frame(rbindlist(v_l, idcol = "index"))
    if(length(removed <- setdiff(names(v_l), unique(v$index))))
        warning("Removed empty Chromatograms: ",
                paste(removed, collapse = ", "))

    v$index <- as.factor(as.integer(v$index))

    if (length(chromVariables)) {
        chromVariables <- unique(as.character(chromVariables))
        chromVariables <- intersect(chromVariables, chromVariables(x))
        if (!length(chromVariables))
            stop("None of the requested 'chromVariables' available in 'x'",
                 call. = FALSE)
        cd <- chromData(x, columns = chromVariables)
        ## number of data points per chromatogram, used to repeat the
        ## chromatogram-level values for each of its rows
        n_rows <- vapply(v_l, nrow, integer(1), USE.NAMES = FALSE)
        for (col in chromVariables)
            v[[col]] <- rep(cd[[col]], times = n_rows)
    }
    if (!is.null(row.names)) {
        if(length(row.names) != nrow(v))
            stop("row.names must be NULL or a vector of length ", nrow(v))

        rownames(v) <- row.names
    }
    v
}

#' Strip NA intensities from paired mz/intensity vectors.
#'
#' Returns a list with cleaned `mz`, `int`, and `n`, or `NULL` if no
#' non-NA values remain.
#'
#' Used in:
#' - `.spectrum_intensities()`
#' @noRd
.strip_na_peaks <- function(mz_j, int_j) {
  if (!anyNA(int_j))
    return(list(mz = mz_j, int = int_j, n = length(mz_j)))
  keep <- !is.na(int_j)
  int_j <- int_j[keep]
  mz_j <- mz_j[keep]
  n <- length(int_j)
  if (n == 0L) NULL else list(mz = mz_j, int = int_j, n = n)
}

#' Compute m/z range boundary indices via binary search.
#'
#' Wraps `findInterval()` to return the lo (first included) and hi (last
#' included) positions for each m/z range in `mzMins`/`mzMaxs`.
#'
#' Used in:
#' - `.spectrum_intensities()`
#' @noRd
.mz_boundaries <- function(mzMins, mzMaxs, mz_j) {
  list(
    lo = findInterval(mzMins, mz_j, left.open = TRUE,
                      checkSorted = FALSE, checkNA = FALSE) + 1L,
    hi = findInterval(mzMaxs, mz_j,
                      checkSorted = FALSE, checkNA = FALSE)
  )
}

#' Find spectra indices within a retention time window.
#'
#' Used in:
#' - `.process_peaks_data()`
#' @noRd
.rt_keep <- function(valid_rt, rt_min, rt_max, n_valid) {
  if (is.finite(rt_min) || is.finite(rt_max))
    which(valid_rt >= rt_min & valid_rt <= rt_max)
  else
    seq_len(n_valid)
}

#' Build a single chromatogram result entry.
#'
#' Constructs a data.frame (or vector when `drop = TRUE`) directly without
#' calling `as.data.frame()`, which avoids its per-call overhead (~10x
#' faster for repeated construction).
#'
#' Used in:
#' - `.process_peaks_data()`
#' @noRd
.make_chrom_entry <- function(rtime, intensity, do_rt, do_int, columns, drop) {
  df <- list()
  if (do_rt) df$rtime <- rtime
  if (do_int) df$intensity <- intensity
  class(df) <- "data.frame"
  attr(df, "row.names") <- .set_row_names(
    if (do_rt) length(rtime) else length(intensity)
  )
  if (drop && length(columns) == 1L) df[[columns]] else df
}

#' Pre-extract and pre-filter spectra data for chromatogram computation.
#'
#' Extracts mz, intensity, and rtime from a Spectra object as plain R lists,
#' removes duplicated retention times, and pre-filters spectra to the global
#' retention time range. Also classifies the request (shared rt, TIC/BPC,
#' cumsum-eligible) to guide downstream dispatch.
#'
#' Used in:
#' - `.process_peaks_data()`
#'
#' @param cd `data.frame` with columns rtMin, rtMax, mzMin, mzMax.
#' @param s `Spectra` object.
#' @param fun Summary function (e.g., `sumi`, `maxi`).
#' @return A named `list` with prepared vectors and classification flags.
#' @importFrom Spectra rtime peaksData filterRanges filterRt
#' @importFrom MsCoreUtils sumi maxi reduce
#' @noRd
.prepare_spectra_input <- function(cd, s, fun) {
  global_rt_min <- min(cd$rtMin)
  global_rt_max <- max(cd$rtMax)
  rtr <- do.call(rbind, reduce(cd$rtMin, cd$rtMax, .check = FALSE))
  n_ranges <- ncol(rtr)
  if (n_ranges == 1L) {
    rt_range <- as.vector(rtr)
    if (rt_range[1L] < rt_range[2L])
      s <- filterRt(s, rt = rt_range)
  } else {
    s <- filterRanges(s, as.vector(rtr), match = "any",
                      spectraVariables = rep("rtime", n_ranges))
  }
  rt <- rtime(s)
  valid_idx <- which(!duplicated(rt) & rt >= global_rt_min & rt <= global_rt_max)
  p <- peaksData(s[valid_idx], return.type = "list")
  mz_list <- lapply(p, `[`, , 1L)
  int_list <- lapply(p, `[`, , 2L)
  rt_mins <- cd$rtMin
  rt_maxs <- cd$rtMax
  mzMins <- cd$mzMin
  mzMaxs <- cd$mzMax
  list(
    valid_rt   = rt[valid_idx],
    valid_mz   = mz_list,
    valid_int  = int_list,
    n_valid    = length(valid_idx),
    rt_mins    = rt_mins,
    rt_maxs    = rt_maxs,
    mzMins     = mzMins,
    mzMaxs     = mzMaxs,
    n_cd       = nrow(cd),
    same_rt    = all(rt_mins == rt_mins[1L]) && all(rt_maxs == rt_maxs[1L]),
    all_tic    = all(is.infinite(mzMins) & mzMins < 0) &&
                 all(is.infinite(mzMaxs) & mzMaxs > 0),
    use_cumsum = identical(fun, sumi)
  )
}

#' Compute intensities for one spectrum across one or more m/z ranges.
#'
#' Core per-spectrum logic shared by `.build_intensity_matrix()` (shared-rt
#' matrix path) and the spectrum-major sweep in `.process_peaks_data()`.
#' Dispatches through three branches: TIC/BPC (no m/z filtering), cumsum (for
#' `sumi`), and generic (e.g. `maxi`).
#'
#' Used in:
#' - `.build_intensity_matrix()`
#' - `.process_peaks_data()`
#'
#' @param mz_j,int_j Numeric vectors of m/z and intensity for one spectrum.
#' @param mzMins,mzMaxs Numeric vectors of m/z bounds (length = n ranges).
#' @param fun Summary function.
#' @param all_tic Logical: all mz ranges infinite (TIC/BPC case)?
#' @param use_cumsum Logical: use cumsum optimisation (for `sumi`)?
#' @return Numeric vector of length `length(mzMins)`.
#' @noRd
.spectrum_intensities <- function(mz_j, int_j, mzMins, mzMaxs,
                                  fun, all_tic, use_cumsum) {
  n_cd <- length(mzMins)
  if (all_tic) return(rep(fun(int_j), n_cd))
  if (use_cumsum) {
    pk <- .strip_na_peaks(mz_j, int_j)
    if (is.null(pk)) return(rep(NA_real_, n_cd))
    cs <- c(0, cumsum(pk$int))
    b <- .mz_boundaries(mzMins, mzMaxs, pk$mz)
    res <- rep(NA_real_, n_cd)
    w <- which(b$lo <= b$hi & b$lo >= 1L & b$hi >= 1L & b$lo <= pk$n)
    if (length(w)) res[w] <- cs[b$hi[w] + 1L] - cs[b$lo[w]]
    return(res)
  }
  n_mz <- length(mz_j)
  if (n_mz == 0L) return(rep(NA_real_, n_cd))
  b <- .mz_boundaries(mzMins, mzMaxs, mz_j)
  vapply(seq_len(n_cd), function(i) {
    if (b$lo[i] <= b$hi[i] && b$lo[i] >= 1L && b$hi[i] <= n_mz)
      fun(int_j[b$lo[i]:b$hi[i]])
    else NA_real_
  }, numeric(1))
}

#' Build intensity matrix for the shared-retention-time path.
#'
#' When all chromatograms share the same retention time window, computes
#' intensities using a spectrum-major loop via `.spectrum_intensities()`.
#'
#' Used in:
#' - `.process_peaks_data()`
#'
#' @param valid_mz,valid_int Lists of m/z and intensity vectors.
#' @param kept Integer indices into `valid_*` for spectra in the rt window.
#' @param mzMins,mzMaxs Numeric vectors of m/z bounds per chromatogram.
#' @param n_cd Number of chromatograms.
#' @param fun Summary function.
#' @param all_tic Logical: all mz ranges infinite (TIC/BPC case)?
#' @param use_cumsum Logical: use cumsum optimisation (for `sumi`)?
#' @return A `matrix` of dimensions `length(kept)` x `n_cd`.
#' @noRd
.build_intensity_matrix <- function(valid_mz, valid_int, kept, mzMins,
                                    mzMaxs, n_cd, fun, all_tic, use_cumsum) {
  n_kept <- length(kept)
  int_mat <- matrix(NA_real_, nrow = n_kept, ncol = n_cd)
  for (j in seq_len(n_kept))
    int_mat[j, ] <- .spectrum_intensities(
      valid_mz[[kept[j]]], valid_int[[kept[j]]],
      mzMins, mzMaxs, fun, all_tic, use_cumsum)
  int_mat
}

#' Compute peaks data from Spectra for ChromBackendSpectra.
#'
#' Aggregates spectra intensities within each chromatogram's m/z and rt range.
#' Shared rt windows use `.build_intensity_matrix()`; otherwise a spectrum-major
#' sweep aggregates each spectrum once for every chromatogram it falls in. Both
#' need `valid_rt` sorted ascending, which the `ChromBackendSpectra`
#' `peaksData()` method guarantees (spectra ordered by `(dataOrigin, rtime)`).
#'
#' Used In:
#' - `peaksData` for `ChromBackendSpectra` class.
#' @importFrom Spectra peaksData
#' @importFrom MsCoreUtils maxi
#' @noRd
.process_peaks_data <- function(cd, s, columns, fun, drop) {
  do_rt <- "rtime" %in% columns
  do_int <- "intensity" %in% columns
  prep <- .prepare_spectra_input(cd, s, fun)
  n_cd <- prep$n_cd
  valid_rt <- prep$valid_rt
  valid_mz <- prep$valid_mz
  valid_int <- prep$valid_int
  n_valid <- prep$n_valid
  if (prep$same_rt) {
    ## Shared rt window: one spectrum-major matrix for all chromatograms.
    kept <- .rt_keep(valid_rt, prep$rt_mins[1L], prep$rt_maxs[1L], n_valid)
    n_kept <- length(kept)
    rtime_out <- valid_rt[kept]
    int_mat <- if (do_int && n_kept > 0L)
      .build_intensity_matrix(valid_mz, valid_int, kept, prep$mzMins,
                              prep$mzMaxs, n_cd, fun, prep$all_tic,
                              prep$use_cumsum)
    return(lapply(seq_len(n_cd), function(i)
      .make_chrom_entry(
        rtime_out,
        if (do_int && n_kept > 0L) int_mat[, i] else numeric(0L),
        do_rt, do_int, columns, drop)))
  }
  ## Different rt windows: valid_rt is sorted, so each is a contiguous [lo, hi]
  ## run. Aggregate each spectrum once, sharing it with every active window.
  stopifnot(!is.unsorted(valid_rt))
  lo <- integer(n_cd)
  hi <- integer(n_cd)
  for (i in seq_len(n_cd)) {
    kept <- .rt_keep(valid_rt, prep$rt_mins[i], prep$rt_maxs[i], n_valid)
    if (length(kept)) {
      lo[i] <- kept[1L]
      hi[i] <- kept[length(kept)]
    } else {
      lo[i] <- 1L
      hi[i] <- 0L
    }
  }
  n_kept <- hi - lo + 1L
  n_kept[n_kept < 0L] <- 0L
  out <- lapply(n_kept, function(m) rep(NA_real_, m))
  if (do_int) {
    is_tic <- is.infinite(prep$mzMins) & prep$mzMins < 0 &
      is.infinite(prep$mzMaxs) & prep$mzMaxs > 0
    nz <- which(n_kept > 0L)
    starts <- split(nz, lo[nz])
    ends <- split(nz, hi[nz])
    active <- integer(0)
    for (j in seq_len(n_valid)) {
      sj <- starts[[as.character(j)]]
      if (!is.null(sj))
        active <- c(active, sj)
      if (length(active)) {
        vals <- .spectrum_intensities(
          valid_mz[[j]], valid_int[[j]], prep$mzMins[active],
          prep$mzMaxs[active], fun, all(is_tic[active]), prep$use_cumsum)
        for (t in seq_along(active)) {
          i <- active[t]
          out[[i]][j - lo[i] + 1L] <- vals[t]
        }
      }
      ej <- ends[[as.character(j)]]
      if (!is.null(ej))
        active <- active[!(active %in% ej)]
    }
  }
  lapply(seq_len(n_cd), function(i)
    .make_chrom_entry(
      valid_rt[if (n_kept[i]) lo[i]:hi[i] else integer(0)],
      if (do_int) out[[i]] else numeric(0L),
      do_rt, do_int, columns, drop))
}

#' Used in:
#' - `backendInitialize()` for `ChrombackendSpectra`
#' @noRd
.spectra_format_chromData <- function(sps) {
    sv <- intersect(
        spectraVariables(sps), c("msLevel", "rtime", "dataOrigin", "polarity",
                                 "scanWindowLowerMz", "scanWindowUpperMz",
                                 "chromSpectraIndex"))
    s <- spectraData(sps, sv)
    data.frame(
        msLevel = unique(s$msLevel),
        rtMin = min(s$rtime, na.rm = TRUE),
        rtMax = max(s$rtime, na.rm = TRUE),
        mzMin = -Inf,
        mzMax = Inf,
        mz = Inf,
        dataOrigin = unique(s$dataOrigin),
        chromSpectraIndex = unique(s$chromSpectraIndex),
        polarity = s$polarity[1L],
        scanWindowLowerLimit = ifelse("scanWindowLowerLimit" %in% sv,
                                      s$scanWindowLowerLimit[1L], NA_real_),
        scanWindowUpperLimit = ifelse("scanWindowUpperLimit" %in% sv,
                                      s$scanWindowUpperLimit[1L], NA_real_)
    )
}

#' Used in:
#' - `factorize()` for `ChrombackendSpectra`
#' @noRd
.ensure_rt_mz_columns <- function(chrom_data, spectra, spectra_f) {
    if (!all(c("mzMin", "mzMax") %in% colnames(chrom_data))) {
        if ("mzMin" %in% colnames(chrom_data) ||
            "mzMax" %in% colnames(chrom_data)) {
            stop("Both 'mzMin' and 'mzMax' must be present if one",
                 " is provided.")
        } else {
            chrom_data$mzMin <- -Inf
            chrom_data$mzMax <- Inf
        }
    }
    if (!all(c("rtMin", "rtMax") %in% colnames(chrom_data))) {
        if ("rtMin" %in% colnames(chrom_data) || "rtMax" %in%
            colnames(chrom_data)) {
            stop("Both 'rtMin' and 'rtMax' must be present if one",
                 " is provided.")
        } else {
            levs <- levels(spectra_f)
            if (is.null(levs)) {
                levs <- unique(as.character(spectra_f))
            }
            rt_mat <- vapply(levs, function(lvl) {
                range(spectra$rtime[spectra_f == lvl], na.rm = TRUE)
            }, numeric(2))
            chrom_idx <- as.character(chrom_data$chromSpectraIndex)
            chrom_data$rtMin <- rt_mat[1, chrom_idx]
            chrom_data$rtMax <- rt_mat[2, chrom_idx]
        }
    }
    chrom_data
}

#' Used in:
#' - `chromExtract()`.
#' @noRd
.validate_chromExtract_input <- function(object,
                                         peak.table,
                                         by,
                                         required_cols = c("rtMin", "rtMax",
                                                           by)) {
    cd <- .chromData(object)
    if (!all(required_cols %in% names(peak.table))) {
        stop("`peak.table` must contain columns: ", paste(required_cols,
                                                          collapse = ", "), ".")
    }

    if (anyNA(peak.table$rtMin) || anyNA(peak.table$rtMax)) {
        stop("Columns 'rtMin' and 'rtMax' in `peak.table` cannot ",
             "contain NA values.")
    }
    if (!all(by %in% names(cd))) {
        stop("All 'by' columns must be present in chromData(object).")
    }
    if (nrow(cd) != nrow(unique(cd[, by, drop = FALSE]))) {
        stop("Combinations of 'by' columns must uniquely identify rows ",
             "in chromData.")
    }
}


#' Used in:
#' - `chromExract()`
#' @noRd
.match_chromdata_peaktable <- function(object, peak.table, by) {
    cd <- .chromData(object)
    chrom_keys <- interaction(cd[, by, drop = FALSE], drop = TRUE)
    peak_keys  <- interaction(peak.table[, by, drop = FALSE], drop = TRUE)

    # ensure all peak.table keys exist in chromData
    missing_keys <- setdiff(levels(peak_keys), levels(chrom_keys))
    if (length(missing_keys)) {
        stop("Some combinations in `peak.table` do not exist in chromData: ",
             paste(missing_keys, collapse = ", "))
    }

    ## Subset the matched chromData only; callers re-subset the backend from
    ## `keep_idx`. Avoids re-validating the whole backend here.
    keep_idx <- chrom_keys %in% peak_keys
    cd <- cd[keep_idx, , drop = FALSE]
    chrom_keys <- droplevels(chrom_keys[keep_idx])

    # align factor levels (so splitting matches between cd and peak.table)
    shared_levels <- intersect(levels(peak_keys), levels(chrom_keys))
    chrom_keys <- factor(as.character(chrom_keys), levels = shared_levels)
    peak_keys  <- factor(as.character(peak_keys),  levels = shared_levels)

    list(cd = cd, keep_idx = keep_idx,
         chrom_keys = chrom_keys, peak_keys = peak_keys)
}

#' Used in:
#' - `chromExtract()`
#' @noRd
.check_overl_columns <- function(object, peak.table, required_cols) {
    overl_cols <- names(peak.table) %in% chromVariables(object)
    extra_cols <- setdiff(names(peak.table)[overl_cols], required_cols)
    if (length(extra_cols)) {
        warning( "The following columns in `peak.table` already exist in ",
                 "`chromData` and will be replaced in the output: ",
                 paste(extra_cols, collapse = ", ")
        )
    }
    overl_cols
}


#' Used in:
#' - `imputePeaksData()`
#' @importFrom stats approx filter loess spline dnorm sd predict
#' @noRd
.impute <- function(x, method, window = 2, span = 0.25, sd = 1,
                    extrapolate = FALSE) {
    if (all(is.na(x))) return(x)

    na_idx <- which(is.na(x))
    if (length(na_idx) == 0) return(x)
    not_na_idx <- which(!is.na(x))
    x_out <- seq_along(x)
    # rule = 2 extrapolates, rule = 1 returns NA outside range
    approx_rule <- if (extrapolate) 2L else 1L
    x[na_idx] <- switch(method,
        linear = approx(not_na_idx, x[not_na_idx], xout = na_idx,
                        rule = approx_rule)$y,
        spline = {
            vals <- spline(not_na_idx, x[not_na_idx],
                           xout = na_idx, method = "natural")$y
            if (!extrapolate) {
                # Set values outside data range to NA
                outside <- na_idx < min(not_na_idx) | na_idx > max(not_na_idx)
                vals[outside] <- NA
            }
            vals
        },
        gaussian = {
            # Create symmetric Gaussian kernel
            kernel_range <- -window:window
            w <- dnorm(kernel_range, mean = 0, sd = sd)
            w <- w / sum(w)

            # Fill missing with linear approx to allow smoothing
            x_filled <- x
            x_filled[is.na(x_filled)] <- approx(not_na_idx, x[not_na_idx],
                                                xout = which(is.na(x_filled)),
                                                rule = approx_rule)$y
            smoothed <- filter(x_filled, filter = w, sides = 2,
                               circular = FALSE)
            smoothed[na_idx]
        },
        loess = {
            fit <- loess(x[not_na_idx] ~ not_na_idx, span = span)
            vals <- predict(fit, newdata = na_idx)
            if (!extrapolate) {
                outside <- na_idx < min(not_na_idx) | na_idx > max(not_na_idx)
                vals[outside] <- NA
            }
            vals
        }
    )
    # Fallback for any remaining NAs (only if extrapolate = TRUE)
    na_remaining <- is.na(x)
    if (extrapolate && any(na_remaining)) {
        warning("Method chosen could not fill all NAs. ",
                "Falling back to linear interpolation ",
                "for these positions.")
        x[na_remaining] <- approx(not_na_idx, x[not_na_idx],
                                         xout = which(na_remaining),
                                         rule = 2)$y
    }
    x
}


## Used in:
## - BackendInitialize, ChromBackendSpectra method
#' @noRd
.map_spectra_vars <- function(object, spectraVariables) {
    # Check variable validity for mapping from the Spectra object stored in the internal @spectra slot
    spectra <- .spectra(object)
    cd <- .chromData(object)
    if (!all(spectraVariables %in% spectraVariables(spectra)))
        stop("All 'spectraVariables' must exist in the Spectra object.")
    if (any(spectraVariables %in% colnames(cd))) {
        existing <- intersect(spectraVariables, colnames(cd))
        non_replaceable <- vapply(existing, function(v) !all(is.na(cd[[v]])),
                                  logical(1))
        if (any(non_replaceable)) {
            stop("None of the 'spectraVariables' must already exist in the ",
                 "chromData data.frame.")
        }
    }
    idx <- spectra$chromSpectraIndex
    spd <- spectraData(spectra, columns = spectraVariables)

    ## Aggregate and simplify singletons
    aggregated <- as.data.frame(
        lapply(spectraVariables, function(var) {
            res <- tapply(spd[[var]], idx, unique, simplify = FALSE)
            if (all(lengths(res) == 1L)) {
                res <- unlist(res, use.names = TRUE)
            }
            res
        }),
        stringsAsFactors = FALSE
    )
    names(aggregated) <- spectraVariables

    ## match order and combine
    aggregated <- aggregated[as.character(cd$chromSpectraIndex), , drop = FALSE]
    cd <- cbind(cd, aggregated)
    rownames(cd) <- NULL
    object@chromData <- cd
    object
}


#' Compute pairwise similarity between two chromatograms.
#'
#' Interpolates both chromatograms onto the union of their retention time
#' points within the overlapping range, then computes the correlation (or a
#' custom similarity via `FUN`).
#'
#' Used in:
#' - `compareChromatograms()`
#'
#' @param x,y `data.frame` with columns `rtime` and `intensity`.
#' @param MAPFUN function to align two chromatograms' retention times.
#'        Defaults to `matchRtime`.
#' @param FUN function to compute similarity from aligned intensities.
#'        Defaults to `cor`.
#' @param mapfun_args `list` of additional arguments passed to `MAPFUN`.
#' @param fun_args `list` of additional arguments passed to `FUN`.
#' @param minPeaks minimum number of overlapping RT points required to compute
#'        the similarity; pairs with fewer points return `NA` (score) and the
#'        actual count (n_peaks). Defaults to `2L`.
#' @return `numeric(2)`: similarity value and number of overlapping RT points.
#' @noRd
.compare_chrom_pair <- function(x, y, MAPFUN = matchRtime, FUN = cor,
                                mapfun_args = list(), fun_args = list(),
                                minPeaks = 2L) {
    aligned <- do.call(MAPFUN, c(list(x, y), mapfun_args))
    n <- length(aligned$x)
    if (n < minPeaks) return(c(NA_real_, n))
    c(do.call(FUN, c(list(aligned$x, aligned$y), fun_args)), n)
}

#' Compute a pairwise similarity array between two lists of peaks data.frames.
#'
#' Compares each chromatogram in `pd_x` with each chromatogram in `pd_y`.
#' When `pd_y` is not provided (default), `pd_x` is compared against itself
#' and the result is a symmetric n x n x 2 array.
#'
#' Used in:
#' - `compareChromatograms()`
#'
#' @param pd_x `list` of `data.frame` each with columns `rtime` and
#'        `intensity`.
#' @param pd_y `list` of `data.frame` each with columns `rtime` and
#'        `intensity`. Defaults to `pd_x` (self-comparison).
#' @param MAPFUN function to align retention times.
#' @param FUN function to compute similarity.
#' @param minPeaks minimum overlapping RT points to compute similarity.
#' @param labelsColumn optional `character` vector of row/column names. Only
#'        meaningful for self-comparison (when `pd_y` is not supplied).
#' @param ... passed to `.compare_chrom_pair()`.
#' @return A numeric array with dimensions `length(pd_x)` x `length(pd_y)` x 2.
#'         Layer 1 contains similarity scores; layer 2 the number of
#'         overlapping retention-time points used for each comparison.
#' @noRd

#' @importFrom BiocParallel bplapply SerialParam

.compare_chromatograms <- function(pd_x, pd_y = pd_x,
                                   MAPFUN = matchRtime, FUN = cor,
                                   minPeaks = 4L, labelsColumn = NULL,
                                   BPPARAM = SerialParam(),
                                   self = FALSE, ...) {
    nx <- length(pd_x)
    ny <- length(pd_y)
    if (nx == 0L || ny == 0L)
        return(array(numeric(0), dim = c(nx, ny, 2L),
                     dimnames = list(NULL, NULL, c("score", "n_peaks"))))

    dots <- list(...)
    mapfun_args <- dots[names(dots) %in% names(formals(MAPFUN))]
    fun_args <- dots[names(dots) %in% names(formals(FUN))]

    .lapply <- if (inherits(BPPARAM, "SerialParam")) lapply else
        function(X, FUN) bplapply(X, FUN, BPPARAM = BPPARAM)

    scores <- matrix(NA_real_, nx, ny)
    counts <- matrix(0L, nx, ny)

    if (self) {
        diag(scores) <- 1
        diag(counts) <- vapply(pd_x, nrow, integer(1L))
        if (nx > 1L) {
            row_vals <- .lapply(seq_len(nx - 1L), function(i) {
                vapply(seq.int(i + 1L, nx), function(j)
                    .compare_chrom_pair(pd_x[[i]], pd_x[[j]], MAPFUN, FUN,
                                        mapfun_args, fun_args, minPeaks),
                    numeric(2L))
            })
            for (i in seq_len(nx - 1L)) {
                js <- seq.int(i + 1L, nx)
                scores[i, js] <- row_vals[[i]][1L, ]
                scores[js, i] <- row_vals[[i]][1L, ]
                counts[i, js] <- row_vals[[i]][2L, ]
                counts[js, i] <- row_vals[[i]][2L, ]
            }
        }
    } else {
        row_vals <- .lapply(seq_len(nx), function(i) {
            vapply(seq_len(ny), function(j)
                .compare_chrom_pair(pd_x[[i]], pd_y[[j]], MAPFUN, FUN,
                                    mapfun_args, fun_args, minPeaks),
                numeric(2L))
        })
        for (i in seq_len(nx)) {
            scores[i, ] <- row_vals[[i]][1L, ]
            counts[i, ] <- row_vals[[i]][2L, ]
        }
    }

    arr <- array(NA_real_, dim = c(nx, ny, 2L),
                 dimnames = list(NULL, NULL, c("score", "n_peaks")))
    arr[, , 1L] <- scores
    arr[, , 2L] <- counts
    if (!is.null(labelsColumn)) {
        dimnames(arr)[[1L]] <- labelsColumn
        dimnames(arr)[[2L]] <- labelsColumn
    }
    arr
}

#' Resolve and validate the labels vector from a chromData column.
#'
#' Used in:
#' - `compareChromatograms()`
#'
#' @param object A `Chromatograms` object.
#' @param labelsColumn `character(1)` column name in `chromData()`, or `NULL`.
#' @return A character vector of labels, or `NULL`.
#' @noRd
.resolve_labels <- function(object, labelsColumn) {
    if (is.null(labelsColumn)) return(NULL)
    if (!is.character(labelsColumn) || length(labelsColumn) != 1L)
        stop("'labelsColumn' must be a single character string")
    labs <- chromData(object)[[labelsColumn]]
    if (is.null(labs))
        stop("Column '", labelsColumn, "' not found in chromData")
    if (anyDuplicated(labs))
        stop("Column '", labelsColumn, "' contains duplicated values")
    labs
}


#' Below are internal accessor functions, used ubiquitously in the package.
#' These directly access the internal slots (e.g., `@chromData`, `@peaksData`,
#' `@spectra`, etc.).
#' These are NOT to be used by general users.
#' @noRd
.backend <- function(object) {
    object@backend
}
.peaksData <- function(object) {
    if (is(object, "Chromatograms")) {
        return(object@backend@peaksData)
    }
    if (is(object, "ChromBackend")) {
        return(object@peaksData)
    }
    stop("'object' must be of class 'Chromatograms' or 'ChromBackend'.")
}
.chromData <- function(object) {
    if (is(object, "Chromatograms")) {
        return(object@backend@chromData)
    }
    if (is(object, "ChromBackend")) {
        return(object@chromData)
    }
    stop("'object' must be of class 'Chromatograms' or 'ChromBackend'.")
}
.inMemory <- function(object) {
    object@inMemory
}
.processing <- function(object) {
    object@processing
}
.processingQueue <- function(object) {
    object@processingQueue
}
.spectra <- function(object) {
    object@spectra
}

#' Compute peak boundaries for a single chromatogram.
#'
#' Finds the retention time boundaries of the tallest peak in a chromatogram by
#' scanning outwards from the apex to the flanking valleys. When the valley
#' intensities exceed a baseline-relative threshold, falls back to a
#' threshold-based boundary search.
#'
#' Used in:
#' - `peakBoundary()`
#'
#' @param rtime numeric vector of retention times.
#' @param intensity numeric vector of intensities.
#' @param threshold numeric(1), fraction of the peak height above baseline
#'        used as a fallback cut-off (default 0.1).
#' @param baselineThreshold numeric(1), fraction of the peak height above
#'        baseline used to validate valley positions (default 0.1).
#' @param baselineQuantile numeric(1), quantile of the intensity distribution
#'        used as the baseline estimate (default 0.1).
#' @return A numeric vector of length 2 (left boundary, right boundary
#'   retention times), or `c(NA_real_, NA_real_)` when no valid peak
#'   is found.
#' @importFrom MsCoreUtils valleys
#' @importFrom stats quantile
#' @noRd
.peak_boundary_one <- function(rtime, intensity, threshold = 0.1,
                               baselineThreshold = 0.1,
                               baselineQuantile = 0.1) {
    n <- length(intensity)
    na_res <- c(NA_real_, NA_real_)
    if (n < 3L)
        return(na_res)
    max_idx <- which.max(intensity)          # integer(0) if all NA
    if (!length(max_idx))
        return(na_res)
    max_int <- intensity[max_idx]
    if (max_int == 0)
        return(na_res)
    has_na <- anyNA(intensity)
    baseline_int <- quantile(intensity, probs = baselineQuantile,
                             na.rm = TRUE, names = FALSE)
    peak_height <- max_int - baseline_int
    baseline_thresh <- baseline_int + peak_height * baselineThreshold
    ## Flanking valleys: scan outwards from the apex to match valleys() (strict
    ## `<` on the left keeps a flat minimum at its first index). NA defers.
    if (has_na) {
        v <- valleys(intensity, max_idx)
        left_idx  <- if ("left"  %in% colnames(v)) v[1L, "left"]  else 1L
        right_idx <- if ("right" %in% colnames(v)) v[1L, "right"] else n
    } else {
        left_idx <- max_idx
        while (left_idx > 1L && !(intensity[left_idx] < intensity[left_idx - 1L] &&
               (left_idx == n || intensity[left_idx] <= intensity[left_idx + 1L])))
            left_idx <- left_idx - 1L
        right_idx <- max_idx
        while (right_idx < n && !((right_idx == 1L ||
               intensity[right_idx] < intensity[right_idx - 1L]) &&
               intensity[right_idx] <= intensity[right_idx + 1L]))
            right_idx <- right_idx + 1L
    }
    left_ok <- !is.na(intensity[left_idx]) &&
        intensity[left_idx] <= baseline_thresh &&
        !(left_idx > 1L && is.na(intensity[left_idx - 1L]))
    right_ok <- !is.na(intensity[right_idx]) &&
        intensity[right_idx] <= baseline_thresh &&
        !(right_idx < n && is.na(intensity[right_idx + 1L]))
    if (!left_ok || !right_ok) {
        thresh_val <- baseline_int + peak_height * threshold
        left_cand  <- which(intensity[seq_len(max_idx)] <= thresh_val)
        right_cand <- which(intensity[max_idx:n] <= thresh_val)
        left_idx  <- if (length(left_cand)) max(left_cand) else 1L
        right_idx <- if (length(right_cand))
            max_idx + min(right_cand) - 1L else n
    }
    c(unname(rtime[left_idx]), unname(rtime[right_idx]))
}
