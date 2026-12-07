# Author: Ming Chen
# E-mail: chenm@big.ac.cn
# Date: 2026.11.1

library(ggplot2)
library(dplyr)

# Reading PPR, MORF, ORRM, and OZ expression files.
ppr <- read.table("PPR_Candidate.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE)
ppr$Family <- "PPR"

morf <- read.table("MORF_Candidate.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE)
morf$Family <- "MORF"

orrm <- read.table("ORRM_Candidate.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE)
orrm$Family <- "ORRM"

oZ <- read.table("OZ_Candidate.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE)
oz$Family <- "OZ"

# Merging all data.
all_data <- bind_rows(ppr, morf, orrm, oz)

# log1p = ln(1 + x)
all_data$Log_Expression <- log1p(all_data$Gene_Median_Expression)

# Boxplot
p <- ggplot(all_data, 
            aes(x = Species, y = Log_Expression, fill = Species)
            ) +
  
  geom_boxplot(outlier.shape = 16,
               outlier.size = 1.5,
               outlier.alpha = 0.6,
               width = 0.6) +
  
  facet_wrap(~ Family) +
  
  scale_fill_brewer(palette = "Set2") +
  theme_bw(base_size = 14) +
  
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1, face = "italic"),
    axis.title.x = element_blank(),
    legend.position = "none",
    panel.grid.minor = element_blank()
  ) +
  
  labs(
    title = "Expression Distribution Across Species by Gene Family",
    y = "Gene Median Expression (log1p scale)"
  )

print(p)

ggsave("Gene_Family_Split_Boxplots.pdf", plot = p, width = 12, height = 9)
ggsave("Gene_Family_Split_Boxplots.png", plot = p, width = 12, height = 9, dpi = 300)