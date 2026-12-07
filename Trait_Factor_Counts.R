# Author: Ming CHEN
# E-mail: chenm@big.ac.cn
# Date: 2026.8.24

# Put libraries here
library(tidyverse)

df <- data.frame(
  Biological_Contexts = c("Development",
                          "Growth",
                          "Abiotic stress resistance",
                          "Morphology",
                          "Unknown",
                          "Photosynthesis",
                          "Biotic stress resistance",
                          "Fertility",
                          "Yield"
                          ),
  Counts = c(104, 102, 24, 20, 23, 9, 2, 1, 1)
)

df$Biological_Contexts <- factor(df$Biological_Contexts, levels = df$Biological_Contexts)

morandi_colors <- c(
  "Development"     = "#D8D2C9",
  "Growth"     = "#B86B63",
  "Abiotic stress resistance" = "#C89B93",
  "Morphology" = "#D1A76E",
  "Unknown"    = "#8CA082",
  "Photosynthesis"     = "#7998A2",
  "Biotic stress resistance" = "#607B8B",
  "Fertility" = "#92889A",
  "Yield" = "#6E6A67"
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