# Author: Ming CHEN
# E-mail: chenm@big.ac.cn
# Date: 2026.8.26

library(ggplot2)
library(ggbreak)

df <- data.frame(
  Lineage = c(
    "Angiosperms", "Angiosperms", "Angiosperms", "Angiosperms",
    "Charophytes", "Charophytes", "Charophytes", "Charophytes",
    "Chlorophytes", "Chlorophytes", "Chlorophytes", "Chlorophytes",
    "Ferns", "Ferns", "Ferns", "Ferns",
    "Gymnosperms", "Gymnosperms", "Gymnosperms", "Gymnosperms",
    "Hornworts", "Hornworts", "Hornworts", "Hornworts",
    "Liverworts", "Liverworts", "Liverworts", "Liverworts",
    "Lycophytes", "Lycophytes", "Lycophytes", "Lycophytes",
    "Mosses", "Mosses", "Mosses", "Mosses",
    "Prasinodermophytes", "Prasinodermophytes", "Prasinodermophytes", "Prasinodermophytes",
    "Rhodophytes", "Rhodophytes", "Rhodophytes", "Rhodophytes",
    "Glaucophytes", "Glaucophytes", "Glaucophytes", "Glaucophytes"
  ),
  Factor = rep(c("PPR", "MORF", "ORRM", "OZ"), 12),
  Count = c(
    161320, 2622, 7011, 792,
    569, 0, 25, 0,
    746, 0, 46, 3,
    4756, 0, 104, 6,
    11601, 137, 197, 4,
    18244, 0, 81, 1,
    312, 0, 27, 3,
    10928, 0, 116, 6,
    4012, 0, 127, 14,
    22, 0, 2, 0,
    215, 0, 22, 0,
    54, 0, 2, 0
  )
)

custom_lineage_order <- c(
  "Glaucophytes",
  "Rhodophytes",
  "Prasinodermophytes",
  "Chlorophytes",
  "Charophytes",
  "Liverworts",
  "Mosses",
  "Hornworts",
  "Lycophytes",
  "Ferns",
  "Gymnosperms",
  "Angiosperms"
)

df$Lineage <- factor(df$Lineage, levels = custom_lineage_order)
df$Factor <- factor(df$Factor, levels = c("PPR", "MORF", "ORRM", "OZ"))

p <- ggplot(df, aes(x = Lineage, y = Count, fill = Factor)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.75) +
  scale_fill_manual(values = c("PPR" = "#C46250", 
                               "MORF" = "#7FA382", 
                               "ORRM" = "#608297", 
                               "OZ" = "#D0A067")) +
  
  scale_y_break(c(800, 2500), space = 0.1, scales = 0.8) +
  scale_y_break(c(8000, 10000), space = 0.1, scales = 0.8) +
  scale_y_break(c(20000, 160000), space = 0.1, scales = 0.8) +
  theme_classic(base_size = 12) +
  
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 10, face = "bold"),
    axis.text.y = element_text(size = 9),
    axis.title = element_text(size = 12, face = "bold"),
    legend.title = element_text(size = 11, face = "bold"),
    legend.position = "right",
    panel.grid.major.x = element_blank()
  ) +
  labs(
    x = "Plant Lineage",
    y = "Number of Candidate Editing Factors",
    fill = "Editing Factor",
    title = "Candidate Editing Factors Across Plant Lineages"
  )

print(p)