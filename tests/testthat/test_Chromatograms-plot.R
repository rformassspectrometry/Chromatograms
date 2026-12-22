#' Run devtools::test_active_file(file = "tests/testthat/test_Chromatograms-plot.R")
#' if make changes to this file.

test_that("plotChromatograms works", {
    vdiffr::expect_doppelganger(
        "plotChromatograms-single",
        function() plotChromatograms(c_full[1])
    )

    vdiffr::expect_doppelganger(
        "plotChromatograms-multiple",
        function() plotChromatograms(c_full)
    )

    vdiffr::expect_doppelganger(
        "plotChromatograms-color",
        function() plotChromatograms(c_full[1:2], col = c("green", "blue"))
    )

    vdiffr::expect_doppelganger(
        "plotChromatograms-one-color",
        function() plotChromatograms(c_full[1:2], col = c("green"))
    )

    vdiffr::expect_doppelganger(
        "plotChromatograms-toomany-color",
        function() plotChromatograms(c_full[1:3], col = c("green", "blue"))
    )

    vdiffr::expect_doppelganger(
        "plotChromatograms-toomany-main",
        function() plotChromatograms(c_full[1:3], main = c("test1", "test2"))
    )

    vdiffr::expect_doppelganger(
        "plotChromatograms-one-title",
        function() plotChromatograms(c_full[1:2], main = "Test Title")
    )

    vdiffr::expect_doppelganger(
        "plotChromatograms-asp05",
        function() plotChromatograms(c_full, asp = 1 / 2)
    )

    vdiffr::expect_doppelganger(
        "plotChromatograms-asp2",
        function() plotChromatograms(c_full, asp = 2)
    )
})

test_that("plotChromatogramsOverlay works", {
    vdiffr::expect_doppelganger(
        "plotChromatogramsOverlay-basic",
        function() plotChromatogramsOverlay(c_full, col = c("red", "blue"))
    )

    vdiffr::expect_doppelganger(
        "plotChromatogramsOverlay-xlim",
        function() plotChromatogramsOverlay(c_full, xlim = c(10, 50))
    )

    vdiffr::expect_doppelganger(
        "plotChromatogramsOverlay-no-axes",
        function() plotChromatogramsOverlay(c_full, axes = FALSE)
    )

    vdiffr::expect_doppelganger(
        "plotChromatogramsOverlay-main-title",
        function() plotChromatogramsOverlay(c_full, main = "Overlay Test")
    )

    vdiffr::expect_doppelganger(
        "plotChromatogramsOverlay-one-sample",
        function() plotChromatogramsOverlay(c_full[1], col = c("red"))
    )
})

test_that(".plot_single_chromatogram works", {
    vdiffr::expect_doppelganger(
        "plot_single_chromatogram-basic",
        function() .plot_single_chromatogram(c_full[1])
    )

    vdiffr::expect_doppelganger(
        "plot_single_chromatogram-xlim",
        function() {
            .plot_single_chromatogram(c_full[1],
                xlim = c(10, 50),
                ylim = c(0, 3000)
            )
        }
    )

    vdiffr::expect_doppelganger(
        "plot_single_chromatogram-color",
        function() .plot_single_chromatogram(c_full[1], col = "purple")
    )

    vdiffr::expect_doppelganger(
        "plot_single_chromatogram-infinite-xlim",
        function() .plot_single_chromatogram(c_full[1], xlim = c(-Inf, Inf))
    )

    vdiffr::expect_doppelganger(
        "plot_single_chromatogram-infinite-ylim",
        function() .plot_single_chromatogram(c_full[1], ylim = c(-Inf, Inf))
    )
})


## Test ggplot figure
test_that("ggplotChromatograms works", {
    vdiffr::expect_doppelganger(
        "ggplotChromatograms-single",
        ggplotChromatograms(c_full[1])
    )

    vdiffr::expect_doppelganger(
        "ggplotChromatograms-multiple",
        ggplotChromatograms(c_full)
    )

    vdiffr::expect_doppelganger(
        "ggplotChromatograms-color",
        ggplotChromatograms(c_full[1:2], col = c("green", "blue"))
    )

    vdiffr::expect_doppelganger(
        "ggplotChromatograms-one-color",
        ggplotChromatograms(c_full[1:2], col = c("green"))
    )

    vdiffr::expect_doppelganger(
        "ggplotChromatograms-toomany-color",
        ggplotChromatograms(c_full[1:3], col = c("green", "blue"))
    )

    vdiffr::expect_doppelganger(
        "ggplotChromatograms-toomany-main",
        ggplotChromatograms(c_full[1:3], main = c("test1", "test2"))
    )

    vdiffr::expect_doppelganger(
        "ggplotChromatograms-one-title",
        ggplotChromatograms(c_full[1:2], main = "Test Title")
    )

    vdiffr::expect_doppelganger(
        "ggplotChromatograms-asp05",
        ggplotChromatograms(c_full, asp = 1 / 2)
    )

    vdiffr::expect_doppelganger(
        "ggplotChromatograms-asp2",
        ggplotChromatograms(c_full, asp = 2)
    )
})

test_that("ggplotChromatogramsOverlay works", {
    vdiffr::expect_doppelganger(
        "ggplotChromatogramsOverlay-basic",
        ggplotChromatogramsOverlay(c_full, col = c("red", "blue"))
    )

    vdiffr::expect_doppelganger(
        "ggplotChromatogramsOverlay-xlim",
        ggplotChromatogramsOverlay(c_full, xlim = c(10, 50))
    )

    vdiffr::expect_doppelganger(
        "ggplotChromatogramsOverlay-no-axes",
        ggplotChromatogramsOverlay(c_full, axes = FALSE)
    )

    vdiffr::expect_doppelganger(
        "ggplotChromatogramsOverlay-main-title",
        ggplotChromatogramsOverlay(c_full, main = "Overlay Test")
    )

    vdiffr::expect_doppelganger(
        "ggplotChromatogramsOverlay-one-sample",
        ggplotChromatogramsOverlay(c_full[1], col = c("red"))
    )
})

test_that(".ggplot_single_chromatogram works", {
    vdiffr::expect_doppelganger(
        "ggplot_single_chromatogram-basic",
        .ggplot_single_chromatogram(c_full[1])
    )

    vdiffr::expect_doppelganger(
        "ggplot_single_chromatogram-xlim",
        .ggplot_single_chromatogram(c_full[1],
                                    xlim = c(10, 50), ylim = c(0, 3000))
    )

    vdiffr::expect_doppelganger(
        "ggplot_single_chromatogram-color",
        .ggplot_single_chromatogram(c_full[1], col = "purple")
    )

    vdiffr::expect_doppelganger(
        "ggplot_single_chromatogram-infinite-xlim",
        .ggplot_single_chromatogram(c_full[1], xlim = c(-Inf, Inf))
    )

    vdiffr::expect_doppelganger(
        "ggplot_single_chromatogram-infinite-ylim",
        .ggplot_single_chromatogram(c_full[1], ylim = c(-Inf, Inf))
    )
})


## Test 3D ggplot figures
test_that("ggplotChromatograms3D works", {
    vdiffr::expect_doppelganger(
        "ggplotChromatograms3D-basic",
        ggplotChromatograms3D(c_full, col = c("red", "blue", "green"))
    )

    vdiffr::expect_doppelganger(
        "ggplotChromatograms3D-xlim",
        ggplotChromatograms3D(c_full, xlim = c(10, 20))
    )

    vdiffr::expect_doppelganger(
        "ggplotChromatograms3D-ylim",
        ggplotChromatograms3D(c_full, ylim = c(10, 1000))
    )

    vdiffr::expect_doppelganger(
        "ggplotChromatograms3D-main-title",
        ggplotChromatograms3D(c_full, main = "3D Test")
    )

    vdiffr::expect_doppelganger(
        "ggplotChromatograms3D-one-sample",
        ggplotChromatograms3D(c_full[1], col = c("red"))
    )

    vdiffr::expect_doppelganger(
        "ggplotChromatograms3D-asp",
        ggplotChromatograms3D(c_full, asp = 0.05)
    )

    vdiffr::expect_doppelganger(
        "ggplotChromatograms3D-hide-index",
        ggplotChromatograms3D(c_full, showIndex = FALSE)
    )

    vdiffr::expect_doppelganger(
        "ggplotChromatograms3D-mz",
        ggplotChromatograms3D(c_full, z = "mz")
    )

    expect_warning(
        vdiffr::expect_doppelganger(
            "ggplotChromatograms3D-mz-warning",
            ggplotChromatograms3D(c_sp, z = "mz")
        ),
        "Chromatograms object contains invalid m/z values")

    expect_error(ggplotChromatograms3D(c_full, colorBy = "not_exist"),
                "must be one of")

    vdiffr::expect_doppelganger(
        "ggplotChromatograms3D-colorBy",
        ggplotChromatograms3D(c_mzr[2:9], colorBy = "precursorMz")
    )

    expect_warning(
        vdiffr::expect_doppelganger(
            "ggplotChromatograms3D-colorBy-red",
            ggplotChromatograms3D(c_mzr[2:9], colorBy = "precursorMz",
                                    col = c("red", "blue"))
        ),regexp = "has 4 groups. Using the default palette.")

    vdiffr::expect_doppelganger(
        "ggplotChromatograms3D-colorBy-all",
        ggplotChromatograms3D(c_mzr[2:9], colorBy = "precursorMz",
                                col = c("red", "blue", "green", "purple"))
    )
})

test_that(".plot3D_chromatogram works", {
    vdiffr::expect_doppelganger(
        "plot3D_chromatogram-basic",
        .plot3D_chromatogram(c_full[1])
    )

    vdiffr::expect_doppelganger(
        "plot3D_chromatogram-xlim",
        .plot3D_chromatogram(c_full[1], xlim = c(10, 50), ylim = c(0, 3000))
    )

    vdiffr::expect_doppelganger(
        "plot3D_chromatogram-ylim",
        .plot3D_chromatogram(c_full[1], xlim = c(0, 100), ylim = c(0, 2000))
    )

    vdiffr::expect_doppelganger(
        "plot3D_chromatogram-color",
        .plot3D_chromatogram(c_full[1], col = "purple")
    )

    vdiffr::expect_doppelganger(
        "plot3D_chromatogram-infinite-xlim",
        .plot3D_chromatogram(c_full[1], xlim = c(-Inf, Inf))
    )

    vdiffr::expect_doppelganger(
        "plot3D_chromatogram-infinite-ylim",
        .plot3D_chromatogram(c_full[1], ylim = c(-Inf, Inf))
    )
})
