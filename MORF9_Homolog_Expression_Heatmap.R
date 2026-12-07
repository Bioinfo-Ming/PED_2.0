# Author: Ming Chen
# E-mail: chenm@big.ac.cn
# Date: 2026.11.2

library(ggplot2)
library(dplyr)

df <- read.delim("MORF9_Homolog_Expression.txt", 
                 header = TRUE, 
                 sep = "\t")

df <- df %>%
  mutate(Log_Expression = log2(MORF9_Median_Expression + 1))

df$Row_Label <- "Expression"

df$Gene_ID <- factor(df$Gene_ID, 
                     levels = c("AT1G11430",
                                "LOC106362147",
                                "LOC106367002",
                                "LOC106401342",
                                "LOC106398365",
                                "LOC8076540",
                                "LOC111402311",
                                "LOC111368729",
                                "LOC100499694",
                                "LOC100788853",
                                "AT4G20020",
                                "AT5G44780",
                                "AT3G06790",
                                "AT1G72530",
                                "AT3G15000",
                                "AT3G20930",
                                "AT1G32580",
                                "AT2G35240"
                                ))

p <- ggplot(df, aes(x = Gene_ID, y = Row_Label, fill = Log_Expression)) +
  
  geom_tile(color = "white", linewidth = 0.5) +
  
  scale_fill_gradient(low = "white", high = "#FF6B6B", name = "Log2(Expr + 1)") +
  
  theme_minimal(base_size = 12) +
  
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, face = "bold"),
    axis.text.y = element_text(face = "bold"),
    panel.grid = element_blank(),
    plot.title = element_text(face = "bold", hjust = 0.5, size = 14)
  ) +
  
  labs(
    title = "MORF9 Gene Expression Heatmap (Log2 Transformed)",
    x = "Gene ID",
    y = ""
  )

print(p)