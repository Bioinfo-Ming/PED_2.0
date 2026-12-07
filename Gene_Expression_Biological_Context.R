# Author: Ming CHEN
# E-mail: chenm@big.ac.cn
# Date: 2026.8.24

# Put libraries here
library(tidyverse)

df <- data.frame(
  Biological_Contexts = c("Abiotic", "Anatomy", "Biotic", "Development", "Genotype", "Hormone"),
  Counts = c(792, 480, 384, 666, 744, 216)
)

df$Biological_Contexts <- factor(df$Biological_Contexts, levels = df$Biological_Contexts)

morandi_colors <- c(
  "Abiotic"     = "#7B8B6F",
  "Anatomy"     = "#968C83",
  "Biotic"      = "#8FA3A7",
  "Development" = "#A07A72",
  "Genotype"    = "#D0A678",
  "Hormone"     = "#6E7A8A"
)

ggplot(df, aes(x = Biological_Contexts, y = Counts, fill = Biological_Contexts)) +
  geom_bar(stat = "identity", width = 0.6, show.legend = FALSE) +
  geom_text(aes(label = Counts), vjust = -0.5, size = 3.8, color = "#333333", fontface = "bold") +
  scale_fill_manual(values = morandi_colors) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(
    x = "Biological Contexts",
    y = "Counts",
    title = "Distribution of Biological Contexts"
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black", vjust = 1),
    axis.text.y = element_text(color = "black"),
    axis.title = element_text(color = "black", face = "bold"),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
    axis.line = element_line(color = "#333333", linewidth = 0.6),
    axis.ticks = element_line(color = "#333333", linewidth = 0.6)
  )