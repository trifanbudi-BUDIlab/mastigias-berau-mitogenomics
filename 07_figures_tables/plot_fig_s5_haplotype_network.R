suppressPackageStartupMessages({
  library(ape)
  library(pegas)
})

base_dir <- "/data/users/fscitfbu/jellyfish_mitogenome"
aln_full <- read.dna(file.path(base_dir, "pop_comp_selection/haplotype_network/Mastigias_n15_13PCG_2rRNA.fasta"), format = "fasta")
labels <- rownames(aln_full)

# Safe matching for both DK*/KB* and DKK*/DKB* IDs
is_dkk <- grepl("^DKK|^DK[0-9]", labels)
pops <- ifelse(is_dkk, "Kuku Lake (DKK, n = 8)", "Kakaban Lake (DKB, n = 7)")

# Colors aligned with Figs. 1, 3, 4, and S1-S4
pop_cols <- c(
  "Kuku Lake (DKK, n = 8)"    = "#fdbb84",  # Pastel orange
  "Kakaban Lake (DKB, n = 7)" = "#9ecae1"   # Pastel blue
)

rrnl_file <- file.path(base_dir, "pop_comp_selection/haplotype_network/Mastigias_n15_rrnL.fasta")
if (file.exists(rrnl_file)) {
  aln_rrnl <- read.dna(rrnl_file, format = "fasta")
  rrnl_src <- "Mastigias_n15_rrnL.fasta"
} else {
  aln_rrnl <- aln_full[, 1:1642]
  rrnl_src <- "fallback aln_full[, 1:1642]"
}

cat(sprintf("rrnL source: %s | n=%d | len=%d bp\n", rrnl_src, nrow(aln_rrnl), ncol(aln_rrnl)))
cat(sprintf("13PCG+2rRNA: n=%d | len=%d bp\n", nrow(aln_full), ncol(aln_full)))

make_panel <- function(dna_obj, panel_letter, subtitle_txt, scale_r, size_mult, mut_mode, label_cex) {
  h <- haplotype(dna_obj)
  net <- haploNet(h)
  ind_hap <- with(
    utils::stack(setNames(attr(h, "index"), rownames(h))),
    table(hap = ind, pop = pops[values])
  )
  cat(sprintf("Panel %s: %d haplotypes\n", panel_letter, nrow(h)))
  plot(
    net,
    size = sqrt(attr(net, "freq")) * size_mult,
    pie = ind_hap,
    bg = pop_cols[colnames(ind_hap)],
    scale.ratio = scale_r,
    cex = label_cex,
    labels = TRUE,
    show.mutation = mut_mode,
    threshold = 0,
    fast = FALSE
  )
  mtext(bquote(bold(.(panel_letter)) ~ ~ .(subtitle_txt)), side = 3, line = 0.6, adj = 0, cex = 1.05)
}

render_fig <- function() {
  layout(matrix(c(1, 2, 3, 3), nrow = 2, byrow = TRUE), heights = c(5.1, 0.7))
  par(mar = c(1.2, 1.5, 2.4, 1.5), family = "sans")
  make_panel(
    aln_rrnl, "A",
    sprintf("16S rRNA (rrnL, %d bp)", ncol(aln_rrnl)),
    scale_r = 1.4, size_mult = 2.0, mut_mode = 1, label_cex = 0.78
  )
  make_panel(
    aln_full, "B",
    sprintf("13 PCGs + 2 rRNAs (%d bp)", ncol(aln_full)),
    scale_r = 0.55, size_mult = 2.4, mut_mode = 3, label_cex = 0.72
  )
  par(mar = c(0.1, 0.1, 0.1, 0.1))
  plot.new()
  legend(
    "center",
    legend = names(pop_cols),
    pch = 21, pt.bg = pop_cols, col = "#1a1a1a", pt.cex = 2.0,
    horiz = TRUE, bty = "n", cex = 1.05, x.intersp = 1.1, text.width = 0.28
  )
}

out_pdf <- file.path(base_dir, "manuscript_figures_final/Figure_S5_Haplotype_Network_rrnL_vs_13PCG_2rRNA.pdf")
out_png <- file.path(base_dir, "manuscript_figures_final/Figure_S5_Haplotype_Network_rrnL_vs_13PCG_2rRNA.png")

pdf(out_pdf, width = 11.8, height = 5.8, family = "sans")
render_fig()
dev.off()

png(out_png, width = 11.8, height = 5.8, units = "in", res = 600)
render_fig()
dev.off()

cat(sprintf("Saved: %s and %s\n", out_pdf, out_png))
