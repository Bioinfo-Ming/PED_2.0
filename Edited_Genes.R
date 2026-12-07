# Author: Ming CHEN
# E-mail: chenm@big.ac.cn
# Date: 2026.8.24

# Put libraries here
library(tidyverse)

df <- data.frame(
  Biological_Contexts = c("TRX",
                          "TPR",
                          "RPOT",
                          "PPR",
                          "PPO",
                          "PBGD",
                          "PAP",
                          "OZ",
                          "Others",
                          "ORRM",
                          "mTERF",
                          "MORF",
                          "LON",
                          "IspG",
                          "HD TF",
                          "DEVH",
                          "cpRNP",
                          "ADAT"
                          ),
  Counts = c(29, 6, 7, 201, 7, 16, 67, 15, 4, 119, 18, 78, 27, 8, 2, 7, 8, 7)
)

df$Biological_Contexts <- factor(df$Biological_Contexts, levels = df$Biological_Contexts)

ggplot(df, aes(x = Biological_Contexts, y = Counts, fill = Biological_Contexts)) +
  
  geom_bar(stat = "identity", width = 0.6, show.legend = FALSE, fill = "#666666") +
  
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  
  coord_flip() +
  
  labs(
    x = "",
    y = "",
    title = ""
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