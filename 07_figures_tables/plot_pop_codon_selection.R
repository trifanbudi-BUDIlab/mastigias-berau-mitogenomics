#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
})

base_dir <- "/data/users/fscitfbu/jellyfish_mitogenome/pop_comp_selection"

pcg_codon <- read_tsv(file.path(base_dir, "pop_codon_indices_by_pcg_DK_vs_KB.tsv"), show_col_types = FALSE)
rscu_df   <- read_tsv(file.path(base_dir, "pop_rscu_62codons_DK_vs_KB.tsv"), show_col_types = FALSE)
div_df    <- read_tsv(file.path(base_dir, "pop_diversity_divergence_DK_vs_KB.tsv"), show_col_types = FALSE)

# Panel A: Neutrality Plot (GC12 vs GC3 across 13 PCGs, DK vs KB)
neut_df <- pcg_codon %>%
  filter(Population %in% c("Kuku_Lake_DK (n=8)", "Kakaban_Lake_KB (n=8)")) %>%
  mutate(
    Lake = ifelse(grepl("Kuku", Population), "Kuku Lake (DK)", "Kakaban Lake (KB)"),
    GC12 = as.numeric(GC12_pct),
    GC3  = as.numeric(GC3_pct),
    GC3s = as.numeric(GC3s_pct),
    ENc  = as.numeric(ENc_Observed)
  )

p_neut <- ggplot(neut_df, aes(x = GC3, y = GC12, color = Lake, shape = Lake)) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.8) +
  geom_point(size = 2.6, alpha = 0.9) +
  geom_text(
    data = filter(neut_df, Lake == "Kuku Lake (DK)"),
    aes(label = PCG), vjust = -0.7, size = 2.7, fontface = "italic", show.legend = FALSE
  ) +
  scale_color_manual(values = c("Kuku Lake (DK)" = "#0072B2", "Kakaban Lake (KB)" = "#D55E00")) +
  labs(
    title = "A. Neutrality Plot (GC12 vs. GC3)",
    x = "Third-Position GC3 Content (%)",
    y = "Mean First/Second-Position GC12 (%)"
  ) +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"), legend.position = "bottom")

# Panel B: ENc vs GC3s Plot with Wright's Expected Neutral Curve
curve_df <- tibble(GC3s_prop = seq(0.05, 0.95, by = 0.005)) %>%
  mutate(
    GC3s = GC3s_prop * 100,
    ENc_exp = pmin(60, 2 + GC3s_prop + 29 / (GC3s_prop^2 + (1 - GC3s_prop)^2))
  )

p_enc <- ggplot() +
  geom_line(data = curve_df, aes(x = GC3s, y = ENc_exp), linetype = "dashed", color = "grey30", linewidth = 0.8) +
  geom_point(data = neut_df, aes(x = GC3s, y = ENc, color = Lake, shape = Lake), size = 2.6, alpha = 0.9) +
  geom_text(
    data = filter(neut_df, Lake == "Kuku Lake (DK)"),
    aes(x = GC3s, y = ENc, label = PCG), vjust = -0.7, size = 2.7, fontface = "italic"
  ) +
  scale_color_manual(values = c("Kuku Lake (DK)" = "#0072B2", "Kakaban Lake (KB)" = "#D55E00")) +
  labs(
    title = "B. ENc–GC3s Plot (NCBI Genetic Code 4)",
    x = "Synonymous Third-Position GC3s (%)",
    y = "Effective Number of Codons (ENc)"
  ) +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"), legend.position = "bottom")

# Panel C: Mean RSCU Across 62 Sense Codons
rscu_plot_df <- rscu_df %>%
  mutate(Mean_RSCU = as.numeric(Berau16_RSCU_Mean))

p_rscu <- ggplot(rscu_plot_df, aes(x = reorder(Codon, -Mean_RSCU), y = Mean_RSCU, fill = Third_Base)) +
  geom_col(width = 0.78) +
  geom_hline(yintercept = 1.0, linetype = "dashed", color = "grey25", linewidth = 0.5) +
  scale_fill_manual(values = c("A" = "#1B9E77", "T" = "#66A61E", "C" = "#7570B3", "G" = "#D95F02"), name = "3rd Base") +
  labs(
    title = "C. Relative Synonymous Codon Usage (RSCU, Berau Mastigias sp., n = 16)",
    x = "Codon (NCBI Genetic Code 4)",
    y = "Mean RSCU"
  ) +
  theme_bw(base_size = 9.5) +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 6.5),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

# Panel D: Per-Locus Nucleotide Diversity (Pi) and Inter-Lake K2P Distance
loci_keep <- c("cox1", "cox2", "atp8", "atp6", "cox3", "nad2", "nad5", "nad6", "nad3", "nad4l", "nad1", "nad4", "cob", "rrnL", "rrnS")
div_long <- div_df %>%
  filter(Locus %in% loci_keep) %>%
  mutate(
    Locus = factor(Locus, levels = loci_keep),
    `Kuku Lake (DK) Pi` = as.numeric(DK_Pi),
    `Kakaban Lake (KB) Pi` = as.numeric(KB_Pi),
    `Inter-Lake (DK vs KB) K2P` = as.numeric(Between_K2P)
  ) %>%
  select(Locus, `Kuku Lake (DK) Pi`, `Kakaban Lake (KB) Pi`, `Inter-Lake (DK vs KB) K2P`) %>%
  pivot_longer(-Locus, names_to = "Metric", values_to = "Value")

p_div <- ggplot(div_long, aes(x = Locus, y = Value, fill = Metric)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.72) +
  scale_fill_manual(values = c(
    "Kuku Lake (DK) Pi" = "#56B4E9",
    "Kakaban Lake (KB) Pi" = "#E69F00",
    "Inter-Lake (DK vs KB) K2P" = "#009E73"
  )) +
  labs(
    title = "D. Intra-Lake Nucleotide Diversity (Pi) and Inter-Lake K2P Distance Across 15 Loci",
    x = "Mitochondrial Locus",
    y = "Substitutions per Site"
  ) +
  theme_bw(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "italic"),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold"),
    legend.position = "bottom"
  )

final_fig <- (p_neut | p_enc) / p_rscu / p_div + plot_layout(heights = c(1.05, 1.0, 1.1))

ggsave(file.path(base_dir, "Berau_DK_vs_KB_Codon_Selection.pdf"), final_fig, width = 11.5, height = 11.5, dpi = 300)
ggsave(file.path(base_dir, "Berau_DK_vs_KB_Codon_Selection.png"), final_fig, width = 11.5, height = 11.5, dpi = 300)
cat("Saved population-level codon usage and selection figures to:", base_dir, "\n")
